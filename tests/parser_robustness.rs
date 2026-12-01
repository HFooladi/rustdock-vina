//! The parsers must answer, not crash.
//!
//! Every input here is nonsense on purpose. A docking run starts by reading
//! files a user did not write by hand -- output from Meeko, ADFR, Open Babel
//! or another program, sometimes truncated by a full disk or a killed job --
//! so the only acceptable outcomes are a `Molecule` and an `IoError`. A
//! panic takes the process down with a stack trace and a core dump, which
//! tells a user nothing about which file is at fault, and in a screening run
//! loses the whole batch.
//!
//! These are property tests rather than a fuzzing target so that they run in
//! CI on stable Rust with every `cargo test`.

use proptest::prelude::*;
use rustdock_vina::io::{parse_flex_pdbqt, parse_pdbqt, parse_receptor_pdbqt};
use std::io::Write;

/// Write `bytes` to a file and read it back as a ligand, as a rigid
/// receptor and as a flex residue file -- the three grammars. Returns
/// nothing: the point is that it returns at all.
fn parse_every_way(bytes: &[u8]) {
    let dir = tempfile::tempdir().expect("tempdir");
    let path = dir.path().join("input.pdbqt");
    let mut file = std::fs::File::create(&path).expect("create");
    file.write_all(bytes).expect("write");
    file.sync_all().expect("sync");

    let _ = parse_pdbqt(&path);
    let _ = parse_receptor_pdbqt(&path);

    // Flexible side chains are read against a receptor, so give them a
    // one-atom one; the bytes under test are the flex file.
    let rigid_path = dir.path().join("rigid.pdbqt");
    std::fs::write(
        &rigid_path,
        "ATOM      1  N   TYR A  79      24.786   6.752  64.683  1.00  0.00    -0.343 N \n",
    )
    .expect("write receptor");
    let receptor = parse_receptor_pdbqt(&rigid_path).expect("a one-atom receptor parses");
    let _ = parse_flex_pdbqt(&path, &receptor);
}

/// A plausible atom record, to be mutated by the tests below.
const ATOM: &str =
    "ATOM      1  C1  LIG L   1       5.000   4.000   2.000  1.00  0.00     0.000 C ";

proptest! {
    /// Arbitrary bytes, including invalid UTF-8 and NUL.
    #[test]
    fn arbitrary_bytes_never_panic(bytes in proptest::collection::vec(any::<u8>(), 0..512)) {
        parse_every_way(&bytes);
    }

    /// Arbitrary text, which reaches further into the record parsing than
    /// random bytes usually do.
    #[test]
    fn arbitrary_text_never_panic(text in ".{0,512}") {
        parse_every_way(text.as_bytes());
    }

    /// PDBQT keywords in a random order with random numbers: this is what
    /// finds the states the grammar does not expect, such as an ENDBRANCH
    /// with no BRANCH or a branch naming an atom that was never read.
    #[test]
    fn shuffled_pdbqt_records_never_panic(
        records in proptest::collection::vec(
            prop_oneof![
                Just("ROOT".to_string()),
                Just("ENDROOT".to_string()),
                Just("TORSDOF 1".to_string()),
                Just("END_RES".to_string()),
                Just("MODEL 1".to_string()),
                Just("ENDMDL".to_string()),
                Just("TER".to_string()),
                (0u32..4, 0u32..4).prop_map(|(a, b)| format!("BRANCH {a} {b}")),
                (0u32..4, 0u32..4).prop_map(|(a, b)| format!("ENDBRANCH {a} {b}")),
                (0u32..4).prop_map(|n| format!("BEGIN_RES TYR A {n}")),
                (0u32..4).prop_map(|serial| {
                    let mut atom = ATOM.to_string();
                    atom.replace_range(6..11, &format!("{serial:>5}"));
                    atom
                }),
            ],
            0..24,
        )
    ) {
        parse_every_way(records.join("\n").as_bytes());
    }

    /// An atom record cut at every length, as a truncated file leaves it.
    #[test]
    fn truncated_atom_records_never_panic(cut in 0usize..=ATOM.len()) {
        let text = format!("ROOT\n{}\nENDROOT\nTORSDOF 0\n", &ATOM[..cut]);
        parse_every_way(text.as_bytes());
    }

    /// A multibyte character at every byte offset of an atom record. The
    /// fields are fixed byte ranges, and slicing a `str` panics when a range
    /// cuts a character in half: `ATOM  1234é` used to abort the process
    /// with "end byte index 11 is not a char boundary".
    #[test]
    fn multibyte_characters_in_any_column_never_panic(
        at in 0usize..ATOM.len(),
        ch in prop_oneof![Just('é'), Just('…'), Just('🧪')],
    ) {
        let mut line = ATOM.to_string();
        line.replace_range(at..at + 1, &ch.to_string());
        let text = format!("ROOT\n{line}\nENDROOT\nTORSDOF 0\n");
        parse_every_way(text.as_bytes());
    }
}

/// The exact input that used to panic, kept as a plain regression test so
/// that it is checked even if the property tests are ever skipped.
#[test]
fn a_multibyte_character_in_the_serial_number_is_a_parse_error() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("split.pdbqt");
    // 'é' occupies bytes 10..12, so the serial number's range 6..11 ends
    // inside it.
    let line = format!("ATOM  1234é{}", &ATOM[11..]);
    std::fs::write(&path, format!("ROOT\n{line}\nENDROOT\nTORSDOF 0\n")).unwrap();

    let error = parse_pdbqt(&path).expect_err("a split character is not a serial number");
    let message = error.to_string();
    assert!(
        message.contains("serial number"),
        "the error should name the field, got {message}"
    );
}

/// A PDBQT written on Windows has CRLF line endings, and a user on Windows
/// is a user rustdock ships a binary for. `BufRead::lines` strips the `\r`
/// with the `\n`, so such a file parses to exactly the same molecule --
/// pinned here because the parsers match records with `starts_with`, where a
/// stray `\r` would quietly turn `ROOT` into an unknown record.
#[test]
fn crlf_line_endings_parse_the_same_as_lf() {
    let dir = tempfile::tempdir().unwrap();
    let lf_text = std::fs::read_to_string(
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/test_data/ligand.pdbqt"),
    )
    .unwrap();

    let lf = dir.path().join("lf.pdbqt");
    let crlf = dir.path().join("crlf.pdbqt");
    std::fs::write(&lf, lf_text.replace("\r\n", "\n")).unwrap();
    std::fs::write(&crlf, lf_text.replace("\r\n", "\n").replace('\n', "\r\n")).unwrap();

    let from_lf = parse_pdbqt(&lf).expect("the LF ligand parses");
    let from_crlf = parse_pdbqt(&crlf).expect("the CRLF ligand parses");

    assert_eq!(from_lf.atoms.len(), from_crlf.atoms.len());
    assert_eq!(from_lf.torsions.len(), from_crlf.torsions.len());
    assert_eq!(from_lf.pdbqt_records, from_crlf.pdbqt_records);
    for (a, b) in from_lf.atoms.iter().zip(&from_crlf.atoms) {
        assert_eq!(a.atom_type, b.atom_type);
        assert_eq!(a.coordinates, b.coordinates);
        assert_eq!(a.name, b.name);
    }
}
