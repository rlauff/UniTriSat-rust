use super::*;
use std::fs;

#[test]
fn appending_drops_only_a_torn_last_line() {
    let tree = tempfile::tempdir().unwrap();
    let path = tree.path().join("out.jsonl");
    for (before, after) in [
        ("", ""),
        ("{\"index\":1}\n", "{\"index\":1}\n"),
        ("{\"index\":1}\n{\"ind", "{\"index\":1}\n"),
        ("{\"ind", ""),
    ] {
        fs::write(&path, before).unwrap();
        drop(Printer::open(&path, true, &[]).unwrap());
        assert_eq!(fs::read_to_string(&path).unwrap(), after, "{before:?}");
    }
    // A new run truncates; the protected files are refused.
    drop(Printer::open(&path, false, &[]).unwrap());
    assert_eq!(fs::read_to_string(&path).unwrap(), "");
    assert!(Printer::open(&path, false, &[&path]).is_err());
    assert!(Printer::open(tree.path(), false, &[]).is_err());
}

#[test]
fn lines_list_points_and_collected_triangulations() {
    let points = Matrix::new(2, vec![0, 0, 1, 0, 0, 1]).unwrap();
    for collected in [
        Collected::Memory(b"[[0,1,2]]".to_vec()),
        Collected::Memory(Vec::new()),
    ] {
        let empty = matches!(&collected, Collected::Memory(bytes) if bytes.is_empty());
        let mut out = Vec::new();
        Printer::stdout()
            .write(&mut out, 7, Status::Capped, &points, collected)
            .unwrap();
        let expected = if empty { "" } else { "[[0,1,2]]" };
        assert_eq!(
            String::from_utf8(out).unwrap(),
            format!(
                "{{\"index\":7,\"status\":\"capped\",\"points\":[[0,0],[1,0],[0,1]],\"triangulations\":[{expected}]}}\n"
            )
        );
    }
    // Large collections spill to a file and come back unchanged.
    let mut buffer = Buffer::default();
    let chunk = vec![b'1'; MEMORY_LIMIT / 3];
    for _ in 0..4 {
        buffer.append(&chunk).unwrap();
    }
    assert!(buffer.spill.is_some() && buffer.memory.is_empty());
    let collector = Collector {
        state: Mutex::new(buffer),
    };
    let Collected::File(mut file) = collector.finish().unwrap() else {
        panic!("expected a spill file");
    };
    let mut bytes = Vec::new();
    file.read_to_end(&mut bytes).unwrap();
    assert_eq!(bytes.len(), 4 * chunk.len());
}
