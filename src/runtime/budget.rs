//! Memory ceilings and the default managed budget shared by all commands.
use serde::Serialize;
#[cfg(target_os = "linux")]
use std::path::PathBuf;

const KIB: u64 = 1024;
const GIB: u64 = KIB * KIB * KIB;
const FALLBACK_AUTO_BUDGET_BYTES: u64 = 12 * GIB;
const AUTO_MAX_RESERVE_BYTES: u64 = 4 * GIB;
const ZERO_BUDGET: &str = "memory budget must be greater than zero";

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum MemoryBudgetSource {
    Explicit,
    Process,
    Cgroup,
    Physical,
    Fallback,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
pub struct MemoryPlan {
    pub budget_bytes: u64,
    pub source: MemoryBudgetSource,
    pub detected_ceiling_bytes: Option<u64>,
}

pub fn parse_memory_size(value: &str) -> Result<u64, String> {
    let value = value.trim();
    if value.is_empty() {
        return Err("memory size is empty".to_owned());
    }
    let split = value
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(value.len());
    let number = value[..split]
        .parse::<u64>()
        .map_err(|_| "memory size must start with an integer".to_owned())?;
    let suffix = value[split..].trim().to_ascii_lowercase();
    let multiplier = match suffix.as_str() {
        "" | "b" => 1,
        "k" | "kb" | "kib" => 1024,
        "m" | "mb" | "mib" => 1024 * 1024,
        "g" | "gb" | "gib" => 1024 * 1024 * 1024,
        "t" | "tb" | "tib" => 1024_u64.pow(4),
        _ => {
            return Err(
                "memory suffix must be B, K/KB/KiB, M/MB/MiB, G/GB/GiB, or T/TB/TiB (powers of 1024; no suffix means bytes)"
                    .to_owned(),
            );
        }
    };
    if number == 0 {
        return Err(ZERO_BUDGET.to_owned());
    }
    number
        .checked_mul(multiplier)
        .ok_or_else(|| "memory size overflows u64".to_owned())
}

pub(crate) fn resolve_memory_budget(explicit: Option<u64>) -> Result<MemoryPlan, &'static str> {
    plan_budget(explicit, detected_memory_ceiling())
}

fn plan_budget(
    explicit: Option<u64>,
    detected: Option<(u64, MemoryBudgetSource)>,
) -> Result<MemoryPlan, &'static str> {
    if explicit == Some(0) {
        return Err(ZERO_BUDGET);
    }
    if let Some((ceiling, source)) = detected {
        let safe = auto_budget_from_ceiling(ceiling);
        if safe == 0 {
            return Err("detected memory ceiling leaves no working memory");
        }
        if explicit.is_none_or(|bytes| bytes > safe) {
            return Ok(MemoryPlan {
                budget_bytes: safe,
                source,
                detected_ceiling_bytes: Some(ceiling),
            });
        }
    }
    if let Some(bytes) = explicit {
        return Ok(MemoryPlan {
            budget_bytes: bytes,
            source: MemoryBudgetSource::Explicit,
            detected_ceiling_bytes: None,
        });
    }
    Ok(MemoryPlan {
        budget_bytes: FALLBACK_AUTO_BUDGET_BYTES,
        source: MemoryBudgetSource::Fallback,
        detected_ceiling_bytes: None,
    })
}

fn auto_budget_from_ceiling(ceiling: u64) -> u64 {
    ceiling - ceiling.div_ceil(4).min(AUTO_MAX_RESERVE_BYTES)
}

#[cfg(target_os = "linux")]
fn detected_memory_ceiling() -> Option<(u64, MemoryBudgetSource)> {
    let process = std::fs::read_to_string("/proc/self/limits")
        .ok()
        .and_then(|text| linux_address_space_limit(&text));
    select_linux_memory_ceiling(linux_mem_total(), linux_cgroup_memory_limit(), process)
}

#[cfg(target_os = "linux")]
fn linux_address_space_limit(limits: &str) -> Option<u64> {
    // The first column after the name is the active soft limit in bytes.
    // An unlimited value leaves cgroup and physical ceilings in effect.
    limits.lines().find_map(|line| {
        line.strip_prefix("Max address space")?
            .split_whitespace()
            .next()?
            .parse()
            .ok()
    })
}

#[cfg(target_os = "linux")]
fn select_linux_memory_ceiling(
    physical: Option<u64>,
    cgroup: Option<u64>,
    process: Option<u64>,
) -> Option<(u64, MemoryBudgetSource)> {
    [
        (process, MemoryBudgetSource::Process),
        (cgroup, MemoryBudgetSource::Cgroup),
        (physical, MemoryBudgetSource::Physical),
    ]
    .into_iter()
    .filter_map(|(limit, source)| Some((limit?, source)))
    .min_by_key(|&(bytes, _)| bytes)
}

#[cfg(target_os = "linux")]
fn linux_cgroup_memory_limit() -> Option<u64> {
    let membership = std::fs::read_to_string("/proc/self/cgroup").ok()?;
    let mountinfo = std::fs::read_to_string("/proc/self/mountinfo").ok()?;
    linux_cgroup_memory_limit_from(&membership, &mountinfo, |path| {
        std::fs::read_to_string(path).ok()
    })
}

#[cfg(target_os = "linux")]
fn linux_cgroup_memory_limit_from<F>(
    membership: &str,
    mountinfo: &str,
    mut read_file: F,
) -> Option<u64>
where
    F: FnMut(&std::path::Path) -> Option<String>,
{
    let (v2_path, v1_memory_path) = parse_cgroup_membership(membership);
    let mut limit = None;
    for line in mountinfo.lines() {
        let mut fields = line.split_whitespace();
        let (Some(root), Some(mount_point)) = (fields.nth(3), fields.next()) else {
            continue;
        };
        if !fields.any(|field| field == "-") {
            continue;
        }
        let (Some(fs_type), Some(super_options)) = (fields.next(), fields.nth(1)) else {
            continue;
        };
        let membership_path = if fs_type == "cgroup2" {
            v2_path
        } else if fs_type == "cgroup"
            && super_options
                .split(',')
                .any(|controller| controller == "memory")
        {
            v1_memory_path
        } else {
            None
        };
        let Some(membership_path) = membership_path else {
            continue;
        };
        let root = decode_mountinfo_path(root);
        let mount_point = decode_mountinfo_path(mount_point);
        let Some(current_dir) = cgroup_mount_path(&root, &mount_point, membership_path) else {
            continue;
        };
        let file_name = if fs_type == "cgroup2" {
            "memory.max"
        } else {
            "memory.limit_in_bytes"
        };
        if let Some(candidate) =
            hierarchy_cgroup_limit(&mount_point, current_dir, file_name, &mut read_file)
        {
            limit = Some(limit.map_or(candidate, |current: u64| current.min(candidate)));
        }
    }
    limit
}

#[cfg(target_os = "linux")]
fn parse_cgroup_membership(text: &str) -> (Option<&str>, Option<&str>) {
    let mut v2 = None;
    let mut v1_memory = None;
    for line in text.lines() {
        let Some((_, rest)) = line.split_once(':') else {
            continue;
        };
        let Some((controllers, path)) = rest.split_once(':') else {
            continue;
        };
        if !path.starts_with('/') {
            continue;
        }
        if controllers.is_empty() {
            v2 = Some(path);
        } else if controllers
            .split(',')
            .any(|controller| controller == "memory")
        {
            v1_memory = Some(path);
        }
    }
    (v2, v1_memory)
}

#[cfg(target_os = "linux")]
fn decode_mountinfo_path(field: &str) -> PathBuf {
    use std::ffi::OsString;
    use std::os::unix::ffi::OsStringExt;

    let bytes = field.as_bytes();
    let mut decoded = Vec::with_capacity(bytes.len());
    let mut index = 0;
    while index < bytes.len() {
        if bytes[index] == b'\\' && index + 3 < bytes.len() {
            let digits = &bytes[index + 1..index + 4];
            if matches!(digits, [b'0'..=b'3', b'0'..=b'7', b'0'..=b'7']) {
                let value = (digits[0] - b'0') * 64 + (digits[1] - b'0') * 8 + (digits[2] - b'0');
                decoded.push(value);
                index += 4;
                continue;
            }
        }
        decoded.push(bytes[index]);
        index += 1;
    }
    PathBuf::from(OsString::from_vec(decoded))
}

#[cfg(target_os = "linux")]
fn cgroup_mount_path(
    mount_root: &std::path::Path,
    mount_point: &std::path::Path,
    membership_path: &str,
) -> Option<PathBuf> {
    let membership = std::path::Path::new(membership_path);
    let relative = membership
        .strip_prefix(mount_root)
        .ok()
        .or_else(|| membership.strip_prefix("/").ok())?;
    Some(mount_point.join(relative))
}

#[cfg(target_os = "linux")]
fn hierarchy_cgroup_limit<F>(
    mount_point: &std::path::Path,
    current_dir: PathBuf,
    file_name: &str,
    read_file: &mut F,
) -> Option<u64>
where
    F: FnMut(&std::path::Path) -> Option<String>,
{
    if !current_dir.starts_with(mount_point) {
        return None;
    }
    let mut limit = None;
    // A parent ceiling is shared with siblings. Discount their current
    // charges once, always relative to the original leaf. The leaf itself
    // includes this process and is already covered by the plan.
    // Clean inactive file pages can be dropped at once and do not count.
    let usage = if file_name == "memory.max" {
        "memory.current"
    } else {
        "memory.usage_in_bytes"
    };
    let mut leaf = None;
    for dir in current_dir.ancestors() {
        if let Some(value) = read_file(&dir.join(file_name))
            .as_deref()
            .and_then(parse_cgroup_limit)
        {
            let siblings = if dir == current_dir {
                0
            } else {
                // A finite ancestor charges the whole subtree. Subtract
                // our own usage once and discount only clean sibling cache.
                let mut sample = |path: &std::path::Path| {
                    let used = read_file(&path.join(usage))
                        .as_deref()
                        .and_then(parse_cgroup_limit);
                    let clean = read_file(&path.join("memory.stat"))
                        .as_deref()
                        .and_then(clean_inactive_file);
                    (used, clean)
                };
                let own = *leaf.get_or_insert_with(|| sample(&current_dir));
                let (used, clean) = sample(dir);
                let delta = |parent: Option<u64>, local| {
                    parent.zip(local).map_or(0, |(p, l)| p.saturating_sub(l))
                };
                delta(used, own.0).saturating_sub(delta(clean, own.1))
            };
            let available = value.saturating_sub(siblings);
            limit = Some(limit.map_or(available, |current: u64| current.min(available)));
        }
        if dir == mount_point {
            break;
        }
    }
    limit
}

#[cfg(target_os = "linux")]
fn parse_cgroup_limit(value: &str) -> Option<u64> {
    value
        .trim()
        .parse::<u64>()
        .ok()
        .filter(|&bytes| bytes < (1_u64 << 60))
}

#[cfg(target_os = "linux")]
fn clean_inactive_file(stat: &str) -> Option<u64> {
    let field = |name: &str| {
        stat.lines()
            .find_map(|line| line.strip_prefix(name)?.strip_prefix(' '))?
            .parse::<u64>()
            .ok()
    };
    // Version 1 counts descendants only in the total_ fields. The inactive
    // list excludes tmpfs. Dirty pages must reach storage before reclaim, so
    // they stay charged, as does everything when a field is missing.
    let [inactive, dirty, writeback] = if field("total_inactive_file").is_some() {
        ["total_inactive_file", "total_dirty", "total_writeback"]
    } else {
        ["inactive_file", "file_dirty", "file_writeback"]
    }
    .map(field);
    Some(inactive?.saturating_sub(dirty?.saturating_add(writeback?)))
}

#[cfg(target_os = "linux")]
fn linux_mem_total() -> Option<u64> {
    let text = std::fs::read_to_string("/proc/meminfo").ok()?;
    let line = text.lines().find(|line| line.starts_with("MemTotal:"))?;
    let kib = line.split_whitespace().nth(1)?.parse::<u64>().ok()?;
    kib.checked_mul(KIB)
}

#[cfg(target_os = "macos")]
fn detected_memory_ceiling() -> Option<(u64, MemoryBudgetSource)> {
    let output = std::process::Command::new("sysctl")
        .args(["-n", "hw.memsize"])
        .output()
        .ok()?;
    if !output.status.success() {
        return None;
    }
    let bytes = std::str::from_utf8(&output.stdout)
        .ok()?
        .trim()
        .parse()
        .ok()?;
    Some((bytes, MemoryBudgetSource::Physical))
}

#[cfg(target_os = "windows")]
fn detected_memory_ceiling() -> Option<(u64, MemoryBudgetSource)> {
    #[allow(dead_code)]
    #[repr(C)]
    struct MemoryStatusEx {
        length: u32,
        memory_load: u32,
        total_phys: u64,
        avail_phys: u64,
        total_page_file: u64,
        avail_page_file: u64,
        total_virtual: u64,
        avail_virtual: u64,
        avail_extended_virtual: u64,
    }
    #[link(name = "kernel32")]
    unsafe extern "system" {
        #[link_name = "GlobalMemoryStatusEx"]
        fn global_memory_status_ex(status: *mut MemoryStatusEx) -> i32;
    }
    let mut status = MemoryStatusEx {
        length: std::mem::size_of::<MemoryStatusEx>() as u32,
        memory_load: 0,
        total_phys: 0,
        avail_phys: 0,
        total_page_file: 0,
        avail_page_file: 0,
        total_virtual: 0,
        avail_virtual: 0,
        avail_extended_virtual: 0,
    };
    let ok = unsafe { global_memory_status_ex(&mut status) };
    (ok != 0 && status.total_phys > 0).then_some((status.total_phys, MemoryBudgetSource::Physical))
}

#[cfg(not(any(target_os = "linux", target_os = "macos", target_os = "windows")))]
fn detected_memory_ceiling() -> Option<(u64, MemoryBudgetSource)> {
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn explicit_budget_must_be_positive() {
        assert_eq!(parse_memory_size("0"), Err(ZERO_BUDGET.to_owned()));
        assert_eq!(parse_memory_size("0MiB"), Err(ZERO_BUDGET.to_owned()));
        assert_eq!(resolve_memory_budget(Some(0)), Err(ZERO_BUDGET));
        assert_eq!(resolve_memory_budget(Some(1)).unwrap().budget_bytes, 1);
    }

    #[test]
    fn memory_suffixes_use_powers_of_1024() {
        assert_eq!(parse_memory_size("2"), Ok(2));
        assert_eq!(parse_memory_size("2 b"), Ok(2));
        let unsupported = parse_memory_size("2 XB").unwrap_err();
        for (power, aliases) in ["K/KB/KiB", "M/MB/MiB", "G/GB/GiB", "T/TB/TiB"]
            .into_iter()
            .enumerate()
        {
            assert!(unsupported.contains(aliases));
            for alias in aliases.split('/') {
                let bytes = 2 * 1024_u64.pow(power as u32 + 1);
                assert_eq!(parse_memory_size(&format!("2 {alias}")), Ok(bytes));
                assert_eq!(
                    parse_memory_size(&format!("2{}", alias.to_ascii_lowercase())),
                    Ok(bytes)
                );
            }
        }
        assert!(unsupported.contains("powers of 1024"));
        assert!(parse_memory_size("18446744073709551615KiB").is_err());
    }

    #[test]
    fn explicit_budget_cannot_disable_detected_headroom() {
        let limit = Some((16_000_000_000, MemoryBudgetSource::Cgroup));
        let plan = plan_budget(Some(u64::MAX), limit).unwrap();
        assert_eq!(plan.budget_bytes, 12_000_000_000);
        assert_eq!(plan.source, MemoryBudgetSource::Cgroup);
        assert_eq!(plan_budget(Some(1000), limit).unwrap().budget_bytes, 1000);
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn leaf_only_limit_needs_no_usage_snapshot() {
        let limit = linux_cgroup_memory_limit_from(
            "0::/job",
            "1 2 0:1 / /cg rw - cgroup2 cgroup rw",
            |path| match path.to_str().unwrap() {
                "/cg/job/memory.max" => Some("4096".into()),
                "/cg/memory.max" => Some("max".into()),
                _ => panic!("unexpected usage read: {}", path.display()),
            },
        );
        assert_eq!(limit, Some(4096));
        assert_eq!(
            decode_mountinfo_path(r"/cg/a\040b\777"),
            PathBuf::from(r"/cg/a b\777")
        );
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn ancestor_usage_excludes_the_leaf_once() {
        let limit = fake_cgroup_limit(
            "0::/a/leaf",
            "1 2 0:1 / /cg rw - cgroup2 cgroup rw",
            &[
                ("/cg/a/leaf/memory.max", "1000"),
                ("/cg/a/leaf/memory.current", "100"),
                ("/cg/a/memory.max", "1200"),
                ("/cg/a/memory.current", "500"),
                ("/cg/memory.max", "2000"),
                ("/cg/memory.current", "1300"),
            ],
        );
        assert_eq!(limit, Some(800));
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn sibling_usage_excludes_only_clean_inactive_file_pages() {
        let v2 = |leaf_stat, parent_stat| {
            fake_cgroup_limit(
                "0::/a/leaf",
                "1 2 0:1 / /cg rw - cgroup2 cgroup rw",
                &[
                    ("/cg/a/leaf/memory.current", "100"),
                    ("/cg/a/leaf/memory.stat", leaf_stat),
                    ("/cg/a/memory.max", "1200"),
                    ("/cg/a/memory.current", "900"),
                    ("/cg/a/memory.stat", parent_stat),
                ],
            )
        };
        // Siblings hold 800 bytes: 500 inactive, of which 60 await storage.
        let leaf = "file 40\nfile_dirty 10\nfile_writeback 0\ninactive_file 30\n";
        let parent = "file 700\nshmem 150\nfile_dirty 50\nfile_writeback 20\ninactive_file 530\nactive_file 20\n";
        assert_eq!(v2(leaf, parent), Some(840));
        // Without every count, all sibling usage stays charged.
        assert_eq!(v2("", parent), Some(400));
        assert_eq!(v2(leaf, "inactive_file 530\n"), Some(400));

        let v1 = fake_cgroup_limit(
            "7:memory:/a/leaf",
            "1 2 0:1 / /cg rw - cgroup cgroup rw,memory",
            &[
                ("/cg/a/leaf/memory.usage_in_bytes", "100"),
                (
                    "/cg/a/leaf/memory.stat",
                    "total_dirty 10\ntotal_writeback 0\ntotal_inactive_file 30\n",
                ),
                ("/cg/a/memory.limit_in_bytes", "1200"),
                ("/cg/a/memory.usage_in_bytes", "900"),
                (
                    "/cg/a/memory.stat",
                    "dirty 0\nwriteback 0\ninactive_file 0\ntotal_dirty 50\ntotal_writeback 20\ntotal_inactive_file 530\n",
                ),
            ],
        );
        assert_eq!(v1, Some(840));
    }

    #[test]
    fn auto_budget_reserves_memory_for_the_host() {
        assert_eq!(auto_budget_from_ceiling(GIB + 1), 3 * GIB / 4);
        assert_eq!(auto_budget_from_ceiling(2 * GIB), 3 * GIB / 2);
        assert_eq!(auto_budget_from_ceiling(16 * GIB), 12 * GIB);
        assert_eq!(auto_budget_from_ceiling(8 * GIB), 6 * GIB);
        assert_eq!(auto_budget_from_ceiling(64 * GIB), 60 * GIB);
    }

    #[cfg(target_os = "linux")]
    fn fake_cgroup_limit(membership: &str, mountinfo: &str, files: &[(&str, &str)]) -> Option<u64> {
        use std::collections::HashMap;
        let files = files
            .iter()
            .map(|(path, value)| (PathBuf::from(path), (*value).to_owned()))
            .collect::<HashMap<_, _>>();
        linux_cgroup_memory_limit_from(membership, mountinfo, |path| files.get(path).cloned())
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn detects_cgroup_v2_root_limit() {
        let limit = fake_cgroup_limit(
            "0::/\n",
            "36 25 0:32 / /sys/fs/cgroup rw - cgroup2 cgroup rw\n",
            &[("/sys/fs/cgroup/memory.max", "8589934592\n")],
        );
        assert_eq!(limit, Some(8 * GIB));
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn detects_cgroup_v2_nested_limit_and_ancestor_ceiling() {
        let limit = fake_cgroup_limit(
            "0::/user.slice/session.scope\n",
            "36 25 0:32 / /sys/fs/cgroup rw - cgroup2 cgroup rw\n",
            &[
                (
                    "/sys/fs/cgroup/user.slice/session.scope/memory.max",
                    "max\n",
                ),
                ("/sys/fs/cgroup/user.slice/memory.max", "6442450944\n"),
                ("/sys/fs/cgroup/memory.max", "max\n"),
            ],
        );
        assert_eq!(limit, Some(6 * GIB));
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn detects_cgroup_v1_memory_controller_limit() {
        let limit = fake_cgroup_limit(
            "5:cpu:/ignored\n7:memory:/docker/job\n",
            "40 25 0:35 /docker /sys/fs/cgroup/memory rw - cgroup cgroup rw,memory\n",
            &[(
                "/sys/fs/cgroup/memory/job/memory.limit_in_bytes",
                "4294967296\n",
            )],
        );
        assert_eq!(limit, Some(4 * GIB));
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn unlimited_and_malformed_cgroup_values_fall_back() {
        assert_eq!(
            fake_cgroup_limit(
                "0::/nested\n",
                "36 25 0:32 / /sys/fs/cgroup rw - cgroup2 cgroup rw\n",
                &[
                    ("/sys/fs/cgroup/nested/memory.max", "max\n"),
                    ("/sys/fs/cgroup/memory.max", "max\n"),
                ],
            ),
            None
        );
        assert_eq!(
            fake_cgroup_limit(
                "7:memory:/job\n",
                "40 25 0:35 / /sys/fs/cgroup/memory rw - cgroup cgroup rw,memory\n",
                &[(
                    "/sys/fs/cgroup/memory/job/memory.limit_in_bytes",
                    "9223372036854771712\n",
                )],
            ),
            None
        );
        assert_eq!(
            fake_cgroup_limit(
                "broken\n",
                "also broken\n",
                &[("/sys/fs/cgroup/memory.max", "123\n")],
            ),
            None
        );
        assert_eq!(
            fake_cgroup_limit(
                "0::/missing\n",
                "36 25 0:32 / /sys/fs/cgroup rw - cgroup2 cgroup rw\n",
                &[],
            ),
            None
        );
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn linux_uses_the_lowest_active_limit() {
        let limits = "Max stack size      8388608  unlimited bytes\nMax address space   2147483648 4294967296 bytes\n";
        let process = linux_address_space_limit(limits);
        assert_eq!(process, Some(2 * GIB));
        assert_eq!(
            linux_address_space_limit("Max address space unlimited unlimited bytes"),
            None
        );
        assert_eq!(
            select_linux_memory_ceiling(Some(16 * GIB), Some(8 * GIB), process),
            Some((2 * GIB, MemoryBudgetSource::Process))
        );
        assert_eq!(
            select_linux_memory_ceiling(Some(16 * GIB), Some(GIB), process),
            Some((GIB, MemoryBudgetSource::Cgroup))
        );
        assert_eq!(
            select_linux_memory_ceiling(Some(16 * GIB), Some(8 * GIB), None),
            Some((8 * GIB, MemoryBudgetSource::Cgroup))
        );
        assert_eq!(
            select_linux_memory_ceiling(Some(16 * GIB), Some(32 * GIB), None),
            Some((16 * GIB, MemoryBudgetSource::Physical))
        );
        assert_eq!(
            select_linux_memory_ceiling(Some(16 * GIB), None, None),
            Some((16 * GIB, MemoryBudgetSource::Physical))
        );
    }
}
