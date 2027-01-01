//! The shared offline report envelope. Only trusted, bundled source is executable.
use super::escape_html;
use crate::fragment_record::{AdapterKit, SelectionMode};

pub(crate) fn count(value: u64) -> String {
    let digits = value.to_string();
    let mut out = String::new();
    for (index, digit) in digits.chars().enumerate() {
        if index > 0 && (digits.len() - index).is_multiple_of(3) {
            out.push(',');
        }
        out.push(digit);
    }
    out
}

pub(crate) fn percent(part: u64, whole: u64, decimals: usize) -> String {
    if whole == 0 {
        return "–".to_owned();
    }
    format!("{:.decimals$}%", 100.0 * part as f64 / whole as f64)
}

pub(crate) fn kit(kit: Option<AdapterKit>, mode: SelectionMode) -> &'static str {
    match kit {
        Some(AdapterKit::Truseq) => "TruSeq",
        Some(AdapterKit::Nextera) => "Nextera / DNA Prep",
        Some(AdapterKit::Elevate) => "Element Elevate",
        Some(AdapterKit::Mgi) => "MGI",
        None if mode == SelectionMode::Custom => "Custom",
        None => "None",
    }
}

pub(crate) fn adapter_label(kit: &str) -> String {
    if kit == "None" {
        "No adapters".to_owned()
    } else {
        format!("{kit} adapters")
    }
}

/// Rows of a label and a value, both HTML.
pub(crate) fn table<L: std::fmt::Display, V: std::fmt::Display>(
    html: &mut impl std::fmt::Write,
    rows: impl IntoIterator<Item = (L, V)>,
) -> std::fmt::Result {
    html.write_str("<div class=\"scroll\"><table><tbody>")?;
    for (label, value) in rows {
        write!(
            html,
            "<tr><th scope=\"row\">{label}</th><td>{value}</td></tr>"
        )?;
    }
    html.write_str("</tbody></table></div>")
}

pub(crate) fn files<'a>(
    html: &mut impl std::fmt::Write,
    files: impl IntoIterator<Item = (&'a str, Option<&'a str>)>,
) -> std::fmt::Result {
    struct Link<'a>(&'a str);
    impl std::fmt::Display for Link<'_> {
        fn fmt(&self, out: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
            let file = escape_html(self.0);
            write!(out, r#"<a href="{file}"><code>{file}</code></a>"#)
        }
    }
    table(
        html,
        files
            .into_iter()
            .filter_map(|(label, file)| Some((label, Link(file?)))),
    )
}

/// Columns of numbers. The first column holds the row labels.
pub(crate) fn number_rows<L: std::fmt::Display, V: IntoIterator>(
    html: &mut impl std::fmt::Write,
    head: &[&str],
    rows: impl IntoIterator<Item = (L, V)>,
) -> std::fmt::Result
where
    V::Item: std::fmt::Display,
{
    html.write_str(r#"<div class="scroll"><table class="num"><thead><tr>"#)?;
    for name in head {
        write!(html, r#"<th scope="col">{name}</th>"#)?;
    }
    html.write_str("</tr></thead><tbody>")?;
    for (label, values) in rows {
        write!(html, r#"<tr><th scope="row">{label}</th>"#)?;
        for value in values {
            write!(html, "<td>{value}</td>")?;
        }
        html.write_str("</tr>")?;
    }
    html.write_str("</tbody></table></div>")
}

// Hold only a possible leading E2 or E2 80 between writes. All other UTF-8
// bytes are copied verbatim, including multibyte scalars split by serde.
struct ScriptData<'a, W> {
    out: &'a mut W,
    pending: usize,
}
impl<W: std::io::Write> ScriptData<'_, W> {
    fn drain_prefix(&mut self) -> std::io::Result<()> {
        self.out.write_all(&[0xe2, 0x80][..self.pending])?;
        self.pending = 0;
        Ok(())
    }
}
impl<W: std::io::Write> std::io::Write for ScriptData<'_, W> {
    fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
        let mut start = 0;
        for (i, &b) in bytes.iter().enumerate() {
            if self.pending != 0 {
                match (self.pending, b) {
                    (1, 0x80) => {
                        self.pending = 2;
                        start = i + 1;
                        continue;
                    }
                    (2, 0xa8 | 0xa9) => {
                        self.out
                            .write_all(if b == 0xa8 { br"\u2028" } else { br"\u2029" })?;
                        self.pending = 0;
                        start = i + 1;
                        continue;
                    }
                    _ => self.drain_prefix()?,
                }
            }
            let replacement: &[u8] = match b {
                b'<' => br"\u003c",
                b'>' => br"\u003e",
                b'&' => br"\u0026",
                0xe2 => {
                    self.pending = 1;
                    b""
                }
                _ => continue,
            };
            self.out.write_all(&bytes[start..i])?;
            self.out.write_all(replacement)?;
            start = i + 1;
        }
        self.out.write_all(&bytes[start..])?;
        Ok(bytes.len())
    }
    fn flush(&mut self) -> std::io::Result<()> {
        self.out.flush()
    }
}

fn script_data(
    out: &mut impl std::io::Write,
    value: &impl serde::Serialize,
) -> std::io::Result<()> {
    let mut escaped = ScriptData { out, pending: 0 };
    serde_json::to_writer(&mut escaped, value)?;
    escaped.drain_prefix()
}

pub(crate) fn write(
    out: &mut impl std::io::Write,
    title: &str,
    body: impl std::fmt::Display,
    data: &impl serde::Serialize,
    page: &str,
) -> std::io::Result<()> {
    let mut template = include_str!("web/shell.html");
    let licenses = concat!(
        include_str!("assets/ECHARTS-NOTICE"),
        "\n",
        include_str!("assets/ECHARTS-LICENSE"),
        "\n",
        include_str!("assets/D3-LICENSE"),
        "\n",
        include_str!("assets/ZRENDER-LICENSE"),
        "\n",
        include_str!("assets/TSLIB-LICENSE"),
    );
    for (key, value) in [
        ("{title}", ""),
        ("{css}", include_str!("web/style.css")),
        ("{body}", ""),
        ("{data}", ""),
        ("{licenses}", licenses),
        ("{engine}", include_str!("assets/echarts.min.js")),
        ("{common}", include_str!("web/common.js")),
        ("{charts}", include_str!("web/charts.js")),
        ("{page}", page),
    ] {
        let (before, rest) = template
            .split_once(key)
            .expect("ordered bundled report fields");
        out.write_all(before.as_bytes())?;
        match key {
            "{title}" => write!(out, "{}", escape_html(title))?,
            "{body}" => write!(out, "{body}")?,
            "{data}" => script_data(out, data)?,
            _ => out.write_all(value.as_bytes())?,
        }
        template = rest;
    }
    out.write_all(template.as_bytes())
}

#[cfg(test)]
pub(crate) fn check_document(html: &str) -> serde_json::Value {
    use std::io::Write;
    use std::process::{Command, Stdio};
    let marker = r#"<script type="application/json" id="citlali-report-data">"#;
    assert_eq!(html.matches(marker).count(), 1);
    assert!(html.contains("<noscript>"));
    assert!(!html.contains("<script src="));
    assert!(html.contains("default-src 'none'"));
    assert_eq!(html.matches("<script>").count(), 2);
    for script in html.split("<script>").skip(1) {
        let source = script.split_once("</script>").unwrap().0;
        let mut node = match Command::new("node")
            .arg("--check")
            .stdin(Stdio::piped())
            .spawn()
        {
            // Building or testing the offline binary does not require a JS toolchain.
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => break,
            result => result.unwrap(),
        };
        node.stdin
            .take()
            .unwrap()
            .write_all(source.as_bytes())
            .unwrap();
        assert!(node.wait().unwrap().success());
    }
    let json = html
        .split_once(marker)
        .unwrap()
        .1
        .split_once("</script>")
        .unwrap()
        .0;
    serde_json::from_str(json).unwrap()
}

#[cfg(test)]
mod tests {
    #[test]
    fn chart_scales_and_distributions() {
        match std::process::Command::new("node")
            .arg(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/report/web/charts.test.js"
            ))
            .status()
        {
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => (),
            status => assert!(status.unwrap().success()),
        }
    }

    #[test]
    fn script_data_round_trips_markup_and_line_separators() {
        let input = "</script><script>alert(1)</script>&\u{2028}\u{2029}";
        let mut bytes = Vec::new();
        super::script_data(&mut bytes, &input).unwrap();
        let escaped = String::from_utf8(bytes).unwrap();
        assert!(!escaped.contains(['<', '>', '&', '\u{2028}', '\u{2029}']));
        assert_eq!(serde_json::from_str::<String>(&escaped).unwrap(), input);
    }

    #[test]
    fn split_utf8_and_write_failures_are_handled() {
        use std::io::Write;
        let input = "日</script>→&\u{2028}…\u{2029}🍀";
        for size in 1..=input.len() {
            let mut bytes = Vec::new();
            let mut escaped = super::ScriptData {
                out: &mut bytes,
                pending: 0,
            };
            for chunk in input.as_bytes().chunks(size) {
                escaped.write_all(chunk).unwrap();
            }
            escaped.drain_prefix().unwrap();
            assert_eq!(
                String::from_utf8(bytes).unwrap(),
                r"日\u003c/script\u003e→\u0026\u2028…\u2029🍀"
            );
        }
        let mut short = &mut [0; 3][..];
        assert!(super::script_data(&mut short, &input).is_err());
    }
}
