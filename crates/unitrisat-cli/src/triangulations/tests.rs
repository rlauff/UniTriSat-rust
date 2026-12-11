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
fn protected_files_are_refused_before_they_exist() {
    let tree = tempfile::tempdir().unwrap();
    let checkpoint = tree.path().join("F.txt.resume.json");
    let other_name = tree.path().join("sub/../F.txt.resume.json");
    // Neither name exists yet: the checkpoint is written only on interrupt.
    assert!(!checkpoint.exists());
    let error = Printer::open(&other_name, false, &[&checkpoint])
        .err()
        .expect("the future checkpoint is refused");
    assert!(error.to_string().contains("--out must not be"), "{error}");
    assert!(!checkpoint.exists(), "nothing was created");
    // A relative name of the same file is refused too.
    let cwd = std::env::current_dir().unwrap();
    let relative = Path::new("x.jsonl");
    assert!(Printer::open(relative, false, &[&cwd.join("./x.jsonl")]).is_err());
    assert!(!cwd.join("x.jsonl").exists());
    // Another file is fine.
    drop(Printer::open(&tree.path().join("out.jsonl"), false, &[&checkpoint]).unwrap());
    assert_eq!(
        lexical_absolute(Path::new("/a/./b/../c")).unwrap(),
        std::path::absolute("/a/c").unwrap()
    );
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

#[cfg(unix)]
#[test]
fn protected_files_are_refused_through_a_linked_directory() {
    // As on macOS, where the temporary directory `/var/...` is a link to
    // `/private/var/...` and the checkpoint arrives resolved.
    let tree = tempfile::tempdir().unwrap();
    let real = tree.path().join("real");
    fs::create_dir(&real).unwrap();
    let link = tree.path().join("link");
    std::os::unix::fs::symlink(&real, &link).unwrap();
    let checkpoint = real.join("F.txt.resume.json");
    assert!(Printer::open(&link.join("F.txt.resume.json"), false, &[&checkpoint]).is_err());
    assert!(!checkpoint.exists());
    drop(Printer::open(&link.join("out.jsonl"), false, &[&checkpoint]).unwrap());
}
