//! The shared offline report envelope. Only trusted, bundled source is executable.
use super::escape_html;
use crate::fragment_record::{AdapterKit, SelectionMode};
use std::fmt::Write as _;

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
pub(crate) fn table(html: &mut String, rows: &[(String, String)]) {
    html.push_str("<div class=\"scroll\"><table><tbody>");
    for (label, value) in rows {
        write!(
            html,
            "<tr><th scope=\"row\">{label}</th><td>{value}</td></tr>"
        )
        .unwrap();
    }
    html.push_str("</tbody></table></div>");
}

/// Columns of numbers. The first column holds the row labels.
pub(crate) fn number_table(html: &mut String, head: &[&str], rows: &[Vec<String>]) {
    html.push_str("<div class=\"scroll\"><table class=\"num\"><thead><tr>");
    for name in head {
        write!(html, "<th scope=\"col\">{name}</th>").unwrap();
    }
    html.push_str("</tr></thead><tbody>");
    for row in rows {
        write!(html, "<tr><th scope=\"row\">{}</th>", row[0]).unwrap();
        for value in &row[1..] {
            write!(html, "<td>{value}</td>").unwrap();
        }
        html.push_str("</tr>");
    }
    html.push_str("</tbody></table></div>");
}

fn script_data(value: &impl serde::Serialize) -> String {
    let json = serde_json::to_string(value).expect("report fields are JSON serializable");
    let mut out = String::with_capacity(json.len());
    for c in json.chars() {
        match c {
            '<' => out.push_str("\\u003c"),
            '>' => out.push_str("\\u003e"),
            '&' => out.push_str("\\u0026"),
            '\u{2028}' => out.push_str("\\u2028"),
            '\u{2029}' => out.push_str("\\u2029"),
            other => out.push(other),
        }
    }
    out
}

pub(crate) fn render(title: &str, body: &str, data: &impl serde::Serialize, page: &str) -> String {
    format!(
        include_str!("web/shell.html"),
        title = escape_html(title),
        css = include_str!("web/style.css"),
        body = body,
        data = script_data(data),
        licenses = concat!(
            include_str!("assets/ECHARTS-NOTICE"),
            "\n",
            include_str!("assets/ECHARTS-LICENSE"),
            "\n",
            include_str!("assets/D3-LICENSE"),
            "\n",
            include_str!("assets/ZRENDER-LICENSE"),
            "\n",
            include_str!("assets/TSLIB-LICENSE"),
        ),
        engine = include_str!("assets/echarts.min.js"),
        common = include_str!("web/common.js"),
        charts = include_str!("web/charts.js"),
        page = page,
    )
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
        let escaped = super::script_data(&input);
        assert!(!escaped.contains(['<', '>', '&', '\u{2028}', '\u{2029}']));
        assert_eq!(serde_json::from_str::<String>(&escaped).unwrap(), input);
    }
}
