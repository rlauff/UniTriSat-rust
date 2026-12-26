# Worker contract

**Changed 26 Dec (version 2): output is batched; `triangulations` messages now carry `lines` (string[]) instead of `line`.**

Version 2. `dist/` holds the working build, made from `merge2-done` (branch faster-first-solution, 31912902).
All samples and `fixtures/` were recorded from it; texts of errors and warnings are new since the first version.

Files, all in one directory (relative URLs, plain static hosting, no special headers):
`worker.js` (classic worker), `unitrisat.js`, `unitrisat.wasm`, `LICENSES.txt`.

```js
const worker = new Worker('wasm/worker.js');      // same origin
worker.onmessage = ({data}) => { … data.type … };
worker.postMessage({type: 'run', id: 1, name: 'cube.txt', input: text, args: ['--regular', '--flag']});
worker.terminate();                               // cancel; then make a new Worker
```

## Page to worker

| field | meaning |
|---|---|
| `type` | `'run'` |
| `id` | any value; copied into every message of this run |
| `input` | string, content of the polytope file |
| `args` | string[], command-line flags as in the shell, one per element, without the file |
| `name` | optional file name, only for error texts (`error: /cube.txt is not a valid polytope file …`); default `input.txt` |
| `terminal` | optional, default `false`; `true` gives live redraws with ANSI codes, see below |

Runs sent while another one is running are queued. You may send a run before `ready`.
Every run gets a fresh program instance.

## Worker to page

| message | when |
|---|---|
| `{type:'ready', version}` | once, wasm compiled; `version` = `"unitrisat 0.1.0"` |
| `{type:'stdout' or 'stderr', id, text}` | as written. `text` is one or more whole lines with their `\n` (only the very last text of a run may lack it). Append it, do not add newlines |
| `{type:'triangulations', id, lines}` | string[], one entry per finished polytope since the last message, each one JSON object without `\n` |
| `{type:'done', id, exitCode, seconds}` | last message of a run that ended by itself. All output comes before it |
| `{type:'crash', id, message}` | last message instead of `done`: trap or out of memory. `message` is one readable sentence. Terminate the worker and make a new one |
| `{type:'crash', id: null, message}` | the program could not be loaded (download failed, no WebAssembly) |

`exitCode`: 0 success (also "no triangulation exists"), 1 a polytope failed or the input is invalid
(`stderr` says why), 2 wrong flags (`stderr` says why). `--help` and `--version` print to stdout, code 0.

The program runs in a second worker that `worker.js` starts itself; `worker.js` only batches: output is posted at once after a pause,
else at most every 50 ms or per 64 KB, and the rest before `done` or `crash`. Text and lines of one batch come as separate messages,
text first. Cancel only with `terminate()` on your worker, it ends both (Chromium may compute on for 2 s, harmless); lines received before stay valid. Between two messages there can be long silence (one long SAT or LP step),
so run your own elapsed-time clock on the page.

### Triangulation line

`index`: 1-based position in the input. `status`: `ok`, `capped` (`--timeout`/`--max-solutions` hit, not complete),
`reglimit`, `skipped`. `points`: all lattice points of the polytope in input coordinates.
`triangulations`: list of triangulations = lists of simplices = lists of 0-based indices into `points`;
empty = none of the requested type (a proof if `status` is `ok`). A polytope that fails has no line, only stderr.
Without `--all`: at most one triangulation. With `--all` a line can be many megabytes: `JSON.parse` is fine, putting
it into the DOM is not.

## Arguments

All flags of `unitrisat --help` work, with these differences:

- `--out` and `--print-triangulations` are set by the worker. Do not send them (`--out` is rejected as a duplicate, exit code 2).
- One thread. `--parallel` is ignored with a warning on stderr; do not offer it. `--mode split` works like `serial`.
- `--mode incremental` works but finds all intersections first, so it has no advantage; do not offer it.
- `--backend gpu` falls back to the CPU. `--solver kissat` is refused (exit code 2); `picosat` and `cadical` work.
- `--checkpoint` is useless: files vanish with the run.
- Memory limit 4 GB; large inputs end with `crash`. `--timeout <seconds>` and `--max-solutions <N>` give a clean end (`capped`).

Useful for a form: `--all`, `--regular`, `--flag` (both = quadratic), `--solver picosat|cadical`,
`--simplices unimodular|nondegenerate`, `--max-solutions N`, `--timeout S`.

## Progress and `terminal`

- `terminal: false` (default): every progress frame (at most about 10 per second and one per stage) is appended as a new
  block. A run over many polytopes makes a long log. No escape codes.
- `terminal: true`: as in a real terminal. A frame starts with `ESC[<n>A ESC[J` (cursor up n lines, erase to the end). To render: on
  that sequence drop the last n complete lines of the log, then append. Recommended for a page. Texts are coloured by `ESC[<k>m`
  with k = 0 reset, 1 bold, 4 underlined, 31 red, 32 green, 33 yellow (counts, `error:`, `warning:`, `hint:`, usage texts and
  `--help`). These are the only escape codes. One message may hold several frames.
- For a page without a log: `--terminal-output=none` switches the report off, `--terminal-output=initial,table,final` only the live frames.
- `--output-format=tsv` prints result rows to stdout and the report to stderr.

## Real messages

A whole quadratic search over six polytopes (long texts cut with …):

```json
{"type": "run", "id": 1, "name": "six.txt", "input": "0 0 0\n0 1 0\n…", "args": ["--regular", "--flag"]}
{"type": "stdout", "id": 1, "text": "Run started at:                      07:31:44 UTC\nNumber of threads:                   1\nSolve mode:                          Find First\nSolver:                              picosat\nSplit Solving:                       false\nIncremental Solving:                 false\nCompact formula:                     true\nSmall candidate sets first:          true\nIntersection backend selected:       cpu\nNumber of polytopes found:           6\nRestricting to unimodular simplices: true\nLooking for regular triangulations:  true\nLearning regularity conflicts:       false\nLooking for flag triangulations:     true\nEncoding flagness in SAT:            false\nFlag carrier filtering:              disabled\nBreaking symmetries:                 disabled\n\nPolytope: 1/6  |P|=?  |S|=?\nElapsed Time:                 00:00:00\nEstimated Time Left:          learning (need completed job timings)\nQuadratic Triangulatable:     0\nNo quadratic triangulation:   0\nPolytope: 1/6  |P|=16  |S|=13  solving...\nElapsed Time:                 00:00:00\nEstimated Time Left:          learning (need completed job timings)\nNon-regular triangulations:   0\nNon-flag triangulations:      0\nQuadratic Triangulatable:     0\nNo quadratic triangulation:   0\nPolytope: 1/6  |P|=16  |S|=13\nElapsed Time:                 00:00:00\nEstimated Time Left:          learning (need completed job timings)\nNon-regular triangulations:   0\nNon-flag triangulations:      0\nQuadratic Tria …
{"type": "triangulations", "id": 1, "lines": ["{\"index\":1,\"status\":\"ok\",\"points\":[[0,0,0],[1,0,0],[0,1,0],[1,1,0],[0,0,1],[1,0,1],[2,0,1],[3,0,1],[4,0,1],[5,0,1],[6,0,1],[7,0,1],[8,0,1],[9,0,1],[10,0,1],[11,0,1]],\"triangulations\":[[[0,1,2,5],[0,2,4,5],[1,2,3,5],[1,3,5,6],[1,3,6,7],[1,3,7,8],[1,3,8,9],[1,3,9,10],[1,3,10,11],[1,3,11,12],[1,3,12,13],[1,3,13,14],[1,3,14,15]]]}", "{\"index\":2,\"status\":\"ok\",\"points\":[[0,0,0],[1,0,0],[0,1,0],[1,1,0],[0,0,1],[1,0,1],[2,0,1],[3,0,1],[4,0,1],[5,0,1],[6,0,1],[7,0,1],[8,0,1],[9,0,1],[10,0,1],[11,0,1],[12,0,1]],\"triangulations\":[[[0,1,2,5],[0,2,4,5],[1,2,3,5],[1,3,5,6],[1,3,6,7],[1,3,7,8],[1,3,8,9],[1,3,9,10],[1,3,10,11],[1,3,11,12],[1,3,12,13],[1,3,13,14],[1,3,14,15],[1,3,15,16]]]}", "{\"index\":3,\"status\":\"ok\",\"points\":[[0,0,0],[1,0,0],[0,1,0],[1,1,0],[0,0,1],[1,0,1],[2,0,1],[3,0,1],[4,0,1],[5,0,1],[6,0,1],[7,0,1],[8,0,1],[9,0,1],[10,0,1],[11,0,1],[12,0,1],[13,0,1]],\"triangulations\":[[[0,1,2,5],[0,2,4,5],[1,2,3,5],[1,3,5,6],[1,3,6,7],[1,3,7,8],[1,3,8,9],[1,3,9,10],[1,3,10,11],[1,3,11,12],[1,3,12,13],[1,3,13,14],[1,3,14,15],[1,3,15,16],[1,3,16,17]]]}", "{\"index\":4,\"status\":\"ok\",\"points\":[[0,0,0],[1,0,0],[0,1,0],[1,1,0],[0,0,1],[1,0,1],[2,0,1],[3,0,1],[4,0,1],[5,0,1],[6,0,1],[7,0,1],[8,0,1],[9,0,1],[10,0,1],[11,0,1],[12,0,1],[13,0,1],[14,0,1]],\"triangulations\":[[[0,1,2,5],[0,2,4,5],[1,2,3,5],[1,3,5,6],[1,3,6,7],[1,3,7,8],[1,3,8,9],[1,3,9,10],[1,3,10,11],[1,3,11,12],[1,3,12,13],[1,3,13,14],[1,3,14,15],[ …
{"type": "done", "id": 1, "exitCode": 0, "seconds": 0.039}
```

Invalid input, exit code 1:

```json
{"type": "stderr", "id": 1, "text": "error: /bad.txt is not a valid polytope file\n  line 4, byte 3: \"x\" is not an integer\n  expected: one point per line with integer coordinates and a blank line between polytopes,\n            or one polytope per line as [[0,0],[1,0],[0,1]] (see --help)\n"}
{"type": "done", "id": 1, "exitCode": 1, "seconds": 0.009}
```

One of two polytopes fails, exit code 1 (without the `stdout` messages):

```json
{"type": "stderr", "id": 1, "text": "error: polytope 1 (line 1) failed: the polytope is a single point\n"}
{"type": "stderr", "id": 1, "text": "error: 1 of 2 polytopes failed: 1\n  the results of the others are not affected\n  hint: to rerun them with other options, copy them to a new file\n"}
{"type": "triangulations", "id": 1, "lines": ["{\"index\":2,\"status\":\"ok\",\"points\":[[0,0,0],[1,0,0],[0,1,0],[0,0,1]],\"triangulations\":[[[0,1,2,3]]]}"]}
{"type": "done", "id": 1, "exitCode": 1, "seconds": 0.022}
```

Wrong flag, exit code 2; then the same with `terminal: true`:

```json
{"type": "stderr", "id": 1, "text": "error: unexpected argument '--nonsense' found\n\n  hint: to pass '--nonsense' as a value, use '-- --nonsense'\n\nUsage: unitrisat [OPTIONS] <FILE>\n\nFor more information, try '--help'.\n"}
{"type": "done", "id": 1, "exitCode": 2, "seconds": 0.005}
{"type": "stderr", "id": 1, "text": "\u001b[1m\u001b[31merror:\u001b[0m unexpected argument '\u001b[33m--nonsense\u001b[0m' found\n\n  \u001b[32mhint:\u001b[0m to pass '\u001b[33m--nonsense\u001b[0m' as a value, use '\u001b[32m-- --nonsense\u001b[0m'\n\n\u001b[1m\u001b[4mUsage:\u001b[0m \u001b[1munitrisat\u001b[0m [OPTIONS] <FILE>\n\nFor more information, try '\u001b[1m--help\u001b[0m'.\n"}
```

Kissat, exit code 2:

```json
{"type": "stderr", "id": 1, "text": "error: Kissat is not available on this platform\n  hint: use --solver=picosat or --solver=cadical\n"}
{"type": "done", "id": 1, "exitCode": 2, "seconds": 0.006}
```

Time limit reached (without `stdout`):

```json
{"type": "stderr", "id": 1, "text": "warning: the search stopped at --timeout=0.5; its counts are lower bounds\n  hint: use a larger limit\n"}
{"type": "triangulations", "id": 1, "lines": ["{\"index\":1,\"status\":\"capped\",\"points\":[[0,0,0,0,0],[1,0,0,0,0],[0,1,0,0,0],[1,1,0,0,0],[0,0,1,0,0],[1,0,1,0,0],[0,1,1,0,0],[1,1,1,0,0],[0,0,0,1,0],[1,0,0,1,0],[0,1,0,1,0],[1,1,0,1,0],[0,0,1,1,0],[1,0,1,1,0],[0,1,1,1,0],[1,1,1,1,0],[0,0,0,0,1],[1,0,0,0,1],[0,1,0,0,1],[1,1,0,0,1],[0,0,1,0,1],[1,0,1,0,1],[0,1,1,0,1],[1,1,1,0,1],[0,0,0,1,1],[1,0,0,1,1],[0,1,0,1,1],[1,1,0,1,1],[0,0,1,1,1],[1,0,1,1,1],[0,1,1,1,1],[1,1,1,1,1]],\"triangulations\":[] …
{"type": "done", "id": 1, "exitCode": 0, "seconds": 0.771}
```

A redraw with `terminal: true`:

```json
{"type": "stdout", "id": 1, "text": "\u001b[11A\u001b[JPolytope: 2/2  |P|=24  |S|=2640  solving...\nElapsed Time:                 00:00:01\nEstimated Time Left:          ~00:00:00 (low confidence)\nNon-regular triangulations:   0\nRegularity pending/untested:  1067\nNon-flag triangulations:      1068\nTriangulatable:               \u001b[32m1\u001b[0m\nRegularly Triangulatable:     \u001b[32m1\u001b[0m\nFlag Triangulatable:          \u001b[32m1\u001b[0m\nQuadratic Triangulatable:     \u001b[32m1\u001b[0m\nNo unimodular triangulation:  \u001b[31m0\u001b[0m\n"}
```

TSV on stdout, one message per batch:

```json
{"type": "stdout", "id": 1, "text": "# idx\tstatus\tn_triangulations\tn_regular\tn_flag\tn_quadratic\tseconds\n"}
{"type": "stdout", "id": 1, "text": "1\tok\t1\t1\t0\t0\t0.0153\n"}
```

Out of memory (without `stdout`); show the `crash` message, the `stderr` lines before it are only details:

```json
{"type": "stderr", "id": 1, "text": "memory allocation of 805306368 bytes failed\n"}
{"type": "stderr", "id": 1, "text": "note: run with `RUST_BACKTRACE=1` environment variable to display a backtrace\n"}
{"type": "crash", "id": 1, "message": "out of memory: this input needs more than a browser gives a program (at most 4 GB; 3.8 GB were in use)"}
```

`fixtures/*.json` hold complete recordings: `{run, messages: [{atMs, message}]}`; `test/record-all.sh` makes them anew.
