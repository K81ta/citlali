use std::io::{self, Write};

use sha2::{Digest, Sha256};

pub(crate) struct Sha256Writer<W> {
    inner: W,
    hasher: Sha256,
}

impl<W> Sha256Writer<W> {
    pub(crate) fn new(inner: W) -> Self {
        Self {
            inner,
            hasher: Sha256::new(),
        }
    }

    pub(crate) fn get_ref(&self) -> &W {
        &self.inner
    }

    pub(crate) fn digest(&self) -> [u8; 32] {
        self.hasher.clone().finalize().into()
    }
}

impl<W: Write> Write for Sha256Writer<W> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let written = self.inner.write(buf)?;
        self.hasher.update(&buf[..written]);
        Ok(written)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.inner.flush()
    }
}

pub(crate) fn hex_lower(bytes: &[u8]) -> String {
    const HEX: &[u8; 16] = b"0123456789abcdef";
    let mut output = String::with_capacity(bytes.len() * 2);
    for &byte in bytes {
        output.push(HEX[(byte >> 4) as usize] as char);
        output.push(HEX[(byte & 0x0f) as usize] as char);
    }
    output
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn digest_matches_the_bytes_accepted_by_the_inner_writer() {
        let mut writer = Sha256Writer::new(Vec::new());
        writer.write_all(b"citlali").unwrap();
        writer.write_all(b"-output").unwrap();
        let expected: [u8; 32] = Sha256::digest(b"citlali-output").into();
        assert_eq!(writer.digest(), expected);
        assert_eq!(writer.get_ref(), b"citlali-output");
    }

    #[test]
    fn hex_lower_formats_bytes_in_lowercase() {
        assert_eq!(hex_lower(&[]), "");
        assert_eq!(hex_lower(&[0x00, 0x0a, 0x9f, 0xff]), "000a9fff");
    }
}
