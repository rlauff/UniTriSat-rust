//! Strict version-one file protocol used by the Julia compatibility package.
//! Mathematical work is delegated to [`job::run_detailed`].

use crate::{
    job::{self, Mode, Settings},
    message,
};
use serde::{Deserialize, Serialize};
use std::{
    fs::File,
    io::{BufReader, Write},
    num::NonZeroU64,
    path::{Path, PathBuf},
    time::Instant,
};
use unitrisat::{Goal, Matrix, Retain, Simplices, input};

/// Protocol, input, computation or output failure. No partial batch is successful.
#[derive(Debug, thiserror::Error)]
pub enum BridgeError {
    /// File access failed.
    #[error("I/O failed: {}", message::io_text(.0))]
    Io(#[from] std::io::Error),
    /// The request or response file could not be used.
    #[error(
        "cannot {action} {}: {}",
        message::shown(path),
        message::io_text(source)
    )]
    File {
        /// What was tried, for example `read the request`.
        action: &'static str,
        /// The file.
        path: PathBuf,
        /// The I/O error.
        source: std::io::Error,
    },
    /// JSON was malformed or did not match the strict protocol.
    #[error("the request is not valid\n{0}")]
    Json(#[from] serde_json::Error),
    /// A value was invalid.
    #[error("invalid request: {0}")]
    Invalid(String),
    /// A polytope file could not be read.
    #[error(transparent)]
    Input(#[from] input::InputError),
    /// The polytope file of the request is malformed or unreadable.
    #[error("{}", polytope_file(path, source))]
    PolytopeFile {
        /// The file.
        path: PathBuf,
        /// What is wrong, and where.
        source: input::InputError,
    },
    /// The computation of one polytope of the batch failed.
    #[error("polytope {index} failed: {source}")]
    Polytope {
        /// The one-based position in the batch.
        index: u64,
        /// The failure.
        source: job::JobError,
    },
    /// A polytope computation failed.
    #[error(transparent)]
    Job(#[from] job::JobError),
    /// The requested worker pool could not start.
    #[error("cannot start the worker threads: {0}")]
    Workers(#[from] rayon::ThreadPoolBuildError),
}

/// The CLI's message, without its reference to the CLI's help.
fn polytope_file(path: &Path, error: &input::InputError) -> String {
    message::input_text(path, error).replace(" (see --help)", "")
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Request {
    protocol: u32,
    input: Input,
    settings: RequestSettings,
    threads: usize,
}

#[derive(Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
enum Input {
    Matrices { matrices: Vec<Vec<Vec<String>>> },
    File { path: PathBuf },
}

#[derive(Deserialize)]
#[serde(rename_all = "snake_case")]
enum Retention {
    None,
    First,
    All,
}

#[derive(Deserialize)]
#[serde(rename_all = "lowercase")]
enum Solver {
    Auto,
    Picosat,
    Cadical,
    Kissat,
}

#[derive(Deserialize)]
#[serde(rename_all = "snake_case")]
enum SearchMode {
    Auto,
    Split,
    // Older adapters ask for modes that the compact formula replaced.
    #[serde(alias = "serial", alias = "incremental")]
    Compact,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RequestSettings {
    /// Older adapters say where to compute intersections, which are gone.
    #[serde(default, rename = "backend")]
    _backend: serde::de::IgnoredAny,
    unimodular: bool,
    regular: bool,
    flag: bool,
    /// Julia's `flag_SAT`: encode flagness in SAT. Optional so that requests
    /// from adapters predating this field remain valid protocol-1 requests.
    #[serde(default)]
    flag_sat: bool,
    find_all: bool,
    keep: Retention,
    solver: Solver,
    mode: SearchMode,
    // `deserialize_with` requires this field to be present, even for null.
    #[serde(deserialize_with = "required_option")]
    max_solutions: Option<String>,
    /// Older adapters send the cap on the regularity tests, which is gone;
    /// null unless the user set it.
    #[serde(default)]
    max_regularity_tests: Option<String>,
}

fn required_option<'de, D>(deserializer: D) -> Result<Option<String>, D::Error>
where
    D: serde::Deserializer<'de>,
{
    Option::<String>::deserialize(deserializer)
}

fn invalid(message: impl Into<String>) -> BridgeError {
    BridgeError::Invalid(message.into())
}

fn coordinate(text: &str) -> Result<i64, BridgeError> {
    let value = text
        .parse::<i64>()
        .map_err(|_| invalid("coordinate must fit i64"))?;
    if value.to_string() != text {
        return Err(invalid("coordinate must be a canonical decimal string"));
    }
    Ok(value)
}

fn cap(text: Option<&str>) -> Result<Option<NonZeroU64>, BridgeError> {
    text.map(|text| {
        let value = text
            .parse::<u64>()
            .map_err(|_| invalid("cap must fit u64"))?;
        if value.to_string() != text {
            return Err(invalid("cap must be a canonical decimal string"));
        }
        NonZeroU64::new(value).ok_or_else(|| invalid("cap must be positive or null"))
    })
    .transpose()
}

impl RequestSettings {
    fn settings(&self) -> Result<(Settings, Retain), BridgeError> {
        if self.flag_sat && !self.flag {
            // The original Julia implementation adds the SAT flag clauses only
            // alongside its per-triangulation flag check.
            return Err(invalid("flag_SAT=true requires flag_triangulation=true"));
        }
        if self.max_regularity_tests.is_some() {
            return Err(invalid(
                "the cap on regularity tests (UNITRISAT_MAX_REGULARITY_TESTS) was removed",
            ));
        }
        Ok((
            Settings::default()
                .with_simplices(if self.unimodular {
                    Simplices::Unimodular
                } else {
                    Simplices::Nondegenerate
                })
                .with_mode(match self.mode {
                    SearchMode::Auto => Mode::Auto,
                    SearchMode::Split => Mode::Split,
                    SearchMode::Compact => Mode::Compact,
                })
                .with_solver(match self.solver {
                    Solver::Auto => unitrisat::Solver::Auto,
                    Solver::Picosat => unitrisat::Solver::PicoSat,
                    Solver::Cadical => unitrisat::Solver::Cadical,
                    Solver::Kissat => unitrisat::Solver::Kissat,
                })
                .with_goal(if self.find_all {
                    Goal::All
                } else {
                    Goal::First
                })
                .with_regular(self.regular)
                .with_flag(self.flag)
                .with_flag_sat(self.flag_sat)
                .with_max_solutions(cap(self.max_solutions.as_deref())?),
            match self.keep {
                Retention::None => Retain::None,
                Retention::First => Retain::First,
                Retention::All => Retain::All,
            },
        ))
    }
}

impl Input {
    fn matrices(self) -> Result<Vec<Matrix>, BridgeError> {
        match self {
            Self::Matrices { matrices } => matrices
                .into_iter()
                .map(|rows| {
                    let width = rows.first().map_or(0, Vec::len);
                    if width == 0 || rows.iter().any(|row| row.len() != width) {
                        return Err(invalid("vertices must be a nonempty rectangular matrix"));
                    }
                    let values = rows
                        .into_iter()
                        .flatten()
                        .map(|text| coordinate(&text))
                        .collect::<Result<Vec<_>, _>>()?;
                    Matrix::new(width, values).map_err(|error| invalid(error.to_string()))
                })
                .collect(),
            Self::File { path } => {
                if !path.is_absolute() {
                    return Err(invalid("input file path must be absolute"));
                }
                let failed = |source| BridgeError::PolytopeFile {
                    path: path.clone(),
                    source,
                };
                input::open_points(&path)
                    .map_err(failed)?
                    .map(|record| record.map(|record| record.vertices).map_err(failed))
                    .collect()
            }
        }
    }
}

type Solutions = Vec<Vec<Vec<Vec<String>>>>;

#[derive(Serialize)]
struct Counts {
    triangulations: String,
    regular: String,
    flag: String,
    quadratic: String,
}

#[derive(Serialize)]
struct Step {
    name: &'static str,
    seconds: f64,
}

#[derive(Serialize)]
struct ResultItem {
    counts: Counts,
    status: &'static str,
    seconds: f64,
    solutions: Solutions,
    steps: [Step; 3],
}

#[derive(Serialize)]
struct Response {
    protocol: u32,
    results: Vec<ResultItem>,
    seconds: f64,
}

fn solutions(detailed: &job::Detailed) -> Result<Solutions, BridgeError> {
    let dimension = detailed.points.columns();
    let width = dimension
        .checked_add(1)
        .ok_or_else(|| invalid("simplex width overflow"))?;
    detailed
        .triangulations
        .iter()
        .map(|triangulation| {
            triangulation
                .iter()
                .map(|&simplex| {
                    let start = usize::try_from(simplex)
                        .ok()
                        .and_then(|s| s.checked_mul(width))
                        .ok_or_else(|| invalid("simplex index overflow"))?;
                    let end = start
                        .checked_add(width)
                        .ok_or_else(|| invalid("simplex end overflow"))?;
                    let indices = detailed
                        .simplices
                        .get(start..end)
                        .ok_or_else(|| invalid("retained simplex index out of range"))?;
                    indices
                        .iter()
                        .map(|&point| {
                            let start = usize::try_from(point)
                                .ok()
                                .and_then(|p| p.checked_mul(dimension))
                                .ok_or_else(|| invalid("point index overflow"))?;
                            let end = start
                                .checked_add(dimension)
                                .ok_or_else(|| invalid("point end overflow"))?;
                            let row = detailed
                                .points
                                .values()
                                .get(start..end)
                                .ok_or_else(|| invalid("retained point index out of range"))?;
                            Ok(row.iter().map(ToString::to_string).collect())
                        })
                        .collect()
                })
                .collect()
        })
        .collect()
}

fn result(detailed: job::Detailed) -> Result<ResultItem, BridgeError> {
    let row = detailed.row;
    let retained = solutions(&detailed)?;
    Ok(ResultItem {
        counts: Counts {
            triangulations: row.triangulations.to_string(),
            regular: row.regular.to_string(),
            flag: row.flag.to_string(),
            quadratic: row.quadratic.to_string(),
        },
        status: row.status.as_str(),
        seconds: row.seconds,
        solutions: retained,
        steps: [
            Step {
                name: "Lattice geometry",
                seconds: detailed.timings.lattice,
            },
            Step {
                name: "Formula construction",
                seconds: detailed.timings.formula,
            },
            Step {
                name: "Search and classification",
                seconds: detailed.timings.search,
            },
        ],
    })
}

fn execute(request: Request) -> Result<Response, BridgeError> {
    let start = Instant::now();
    if request.protocol != 1 {
        return Err(invalid("unsupported protocol version"));
    }
    if request.threads == 0 {
        return Err(invalid("threads must be positive"));
    }
    let (settings, keep) = request.settings.settings()?;
    settings
        .validate()
        .map_err(|error| invalid(error.to_string()))?;
    let matrices = request.input.matrices()?;
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(request.threads)
        .build()?;
    let results = pool.install(|| {
        (1_u64..)
            .zip(&matrices)
            .map(|(index, vertices)| {
                let detailed = job::run_detailed(1, vertices, &settings, keep)
                    .map_err(|source| BridgeError::Polytope { index, source })?;
                result(detailed)
            })
            .collect::<Result<Vec<_>, BridgeError>>()
    })?;
    Ok(Response {
        protocol: 1,
        results,
        seconds: start.elapsed().as_secs_f64(),
    })
}

/// Reads a complete request and writes one complete response after every job
/// succeeds. The response path must not exist, preventing stale-success reuse.
/// Failure always propagates to a nonzero process exit in the bridge executable.
pub fn execute_file(request_path: &Path, response_path: &Path) -> Result<(), BridgeError> {
    let failed = |action, path: &Path| {
        let path = path.to_owned();
        move |source| BridgeError::File {
            action,
            path,
            source,
        }
    };
    let request =
        File::open(request_path).map_err(failed("read the request file", request_path))?;
    let request: Request = serde_json::from_reader(BufReader::new(request))?;
    let response = execute(request)?;
    let bytes = serde_json::to_vec(&response)?;
    let write = || {
        let mut output = File::create_new(response_path)?;
        output.write_all(&bytes)?;
        output.write_all(b"\n")?;
        output.flush()
    };
    write().map_err(failed("write the response file", response_path))
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    fn request() -> serde_json::Value {
        json!({"protocol":1,"threads":1,"input":{"kind":"matrices","matrices":[[["0","0"],["1","0"],["0","1"]]]},"settings":{"backend":"cpu","unimodular":true,"regular":false,"flag":false,"find_all":true,"keep":"all","solver":"picosat","mode":"serial","max_solutions":null,"max_regularity_tests":null}})
    }

    #[test]
    fn flag_sat_restricts_the_search_to_flag_triangulations() {
        let cube = json!([[
            ["0", "0", "0"],
            ["1", "0", "0"],
            ["0", "1", "0"],
            ["1", "1", "0"],
            ["0", "0", "1"],
            ["1", "0", "1"],
            ["0", "1", "1"],
            ["1", "1", "1"]
        ]]);
        let counts = |flag_sat: Option<bool>| {
            let mut value = request();
            value["input"]["matrices"] = cube.clone();
            value["settings"]["flag"] = json!(true);
            value["settings"]["keep"] = json!("none");
            if let Some(flag_sat) = flag_sat {
                value["settings"]["flag_sat"] = json!(flag_sat);
            }
            let response = execute(serde_json::from_value(value).unwrap()).unwrap();
            let counts = &response.results[0].counts;
            (counts.triangulations.clone(), counts.flag.clone())
        };
        // Requests without the optional field keep the per-triangulation check.
        assert_eq!(counts(None), ("72".into(), "64".into()));
        assert_eq!(counts(Some(false)), counts(None));
        assert_eq!(counts(Some(true)), ("64".into(), "64".into()));
        let mut value = request();
        value["settings"]["flag_sat"] = json!(true);
        let error = execute(serde_json::from_value(value).unwrap())
            .err()
            .unwrap();
        assert!(error.to_string().contains("flag_triangulation"));
    }

    #[test]
    fn kissat_bridge_validates_empty_batches_and_missing_input_before_work() {
        for input in [
            json!({"kind":"matrices","matrices":[]}),
            json!({"kind":"file","path":"/missing-kissat-input"}),
        ] {
            for (key, option) in [
                ("find_all", json!(true)),
                ("regular", json!(true)),
                ("flag", json!(true)),
            ] {
                let mut value = request();
                value["input"] = input.clone();
                value["settings"]["solver"] = json!("kissat");
                value["settings"]["find_all"] = json!(false);
                value["settings"][key] = option;
                let error = execute(serde_json::from_value(value).unwrap())
                    .err()
                    .unwrap();
                assert!(matches!(error, BridgeError::Invalid(_)));
                assert!(error.to_string().contains("Kissat"));
            }
        }
    }

    #[test]
    #[cfg(not(windows))]
    fn kissat_bridge_retains_first_unfiltered_triangulation() {
        for mode in ["auto", "serial", "split", "compact", "incremental"] {
            let mut value = request();
            value["settings"]["solver"] = json!("kissat");
            value["settings"]["find_all"] = json!(false);
            value["settings"]["mode"] = json!(mode);
            let response = execute(serde_json::from_value(value).unwrap()).unwrap();
            assert_eq!(response.results[0].counts.triangulations, "1");
            assert_eq!(response.results[0].solutions.len(), 1);
        }
    }

    #[test]
    fn integers_and_caps_fail_closed() {
        for text in ["+1", "01", "-0", "1.0", " 1", "9223372036854775808"] {
            assert!(coordinate(text).is_err(), "{text}");
        }
        assert_eq!(coordinate("-9223372036854775808").unwrap(), i64::MIN);
        for text in ["0", "-1", "01", "18446744073709551616"] {
            assert!(cap(Some(text)).is_err(), "{text}");
        }
        assert!(cap(None).unwrap().is_none());
    }

    #[test]
    fn unknown_missing_and_wrong_type_fields_fail_closed() {
        let mut value = request();
        value["extra"] = json!(1);
        assert!(serde_json::from_value::<Request>(value).is_err());
        let mut value = request();
        value["settings"]
            .as_object_mut()
            .unwrap()
            .remove("max_solutions");
        assert!(serde_json::from_value::<Request>(value).is_err());
        let mut value = request();
        value["input"]["matrices"][0][0][0] = json!(0);
        assert!(serde_json::from_value::<Request>(value).is_err());
        let mut value = request();
        value["settings"]["solver"] = json!("d4");
        assert!(serde_json::from_value::<Request>(value).is_err());
    }

    #[test]
    fn exact_coordinates_and_empty_batches() {
        let response = execute(serde_json::from_value(request()).unwrap()).unwrap();
        assert_eq!(response.results.len(), 1);
        assert_eq!(response.results[0].counts.triangulations, "1");
        assert_eq!(response.results[0].solutions.len(), 1);
        let mut vertices = response.results[0].solutions[0][0].clone();
        vertices.sort();
        assert_eq!(
            vertices,
            vec![vec!["0", "0"], vec!["0", "1"], vec!["1", "0"]]
        );
        let mut value = request();
        value["input"]["matrices"] = json!([]);
        assert!(
            execute(serde_json::from_value(value).unwrap())
                .unwrap()
                .results
                .is_empty()
        );
    }

    #[test]
    fn coordinate_transport_preserves_values_beyond_f64_precision() {
        let base = 9_007_199_254_740_993_i64;
        let points = Matrix::new(2, vec![base, 0, base + 1, 0, base, 1]).unwrap();
        let detailed = job::Detailed {
            row: job::Row {
                index: 1,
                status: job::Status::Ok,
                triangulations: 1,
                regular: 0,
                flag: 0,
                quadratic: 0,
                seconds: 0.0,
            },
            outcome: unitrisat::Outcome::Complete,
            points,
            simplices: vec![0, 1, 2],
            triangulations: vec![vec![0]],
            timings: job::StageTimes::default(),
        };
        let value = serde_json::to_value(result(detailed).unwrap()).unwrap();
        assert_eq!(value["solutions"][0][0][0][0], "9007199254740993");
        assert_eq!(value["solutions"][0][0][1][0], "9007199254740994");
        assert_eq!(
            coordinate(value["solutions"][0][0][0][0].as_str().unwrap()).unwrap(),
            base
        );
    }

    #[test]
    fn file_input_preserves_order_and_batch_failure_writes_no_success() {
        let unique = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let directory =
            std::env::temp_dir().join(format!("unitrisat-julia-{}-{unique}", std::process::id()));
        std::fs::create_dir(&directory).unwrap();
        let input_path = directory.join("vertices.txt");
        let request_path = directory.join("request.json");
        let response_path = directory.join("response.json");
        std::fs::write(
            &input_path,
            "[[0,0],[1,0],[0,1]]\n[[0,0],[1,0],[0,1],[1,1]]\n",
        )
        .unwrap();
        let mut value = request();
        value["input"] = json!({"kind":"file","path":input_path});
        std::fs::write(&request_path, serde_json::to_vec(&value).unwrap()).unwrap();
        execute_file(&request_path, &response_path).unwrap();
        let response: serde_json::Value =
            serde_json::from_slice(&std::fs::read(&response_path).unwrap()).unwrap();
        assert_eq!(response["results"][0]["counts"]["triangulations"], "1");
        assert_eq!(response["results"][1]["counts"]["triangulations"], "2");
        std::fs::remove_file(&response_path).unwrap();
        // A valid first record followed by an invalid one must not leave an
        // apparently successful prefix response.
        std::fs::write(&input_path, "[[0,0],[1,0],[0,1]]\n[[0,broken]]\n").unwrap();
        assert!(execute_file(&request_path, &response_path).is_err());
        assert!(!response_path.exists());
        // A numerical failure in a later job is also all-or-nothing.
        std::fs::write(&input_path, "[[0,0],[1,0],[0,1]]\n[[0,0],[0,0]]\n").unwrap();
        assert!(execute_file(&request_path, &response_path).is_err());
        assert!(!response_path.exists());
        std::fs::remove_dir_all(directory).unwrap();
    }
}
