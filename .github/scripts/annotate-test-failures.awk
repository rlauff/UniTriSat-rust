# Turns the failure blocks of a `cargo test` log into GitHub error
# annotations, which (unlike job logs) can be read without signing in.
# Usage: awk -f annotate-test-failures.awk test.log
function flush() {
    if (name != "") {
        title = name
        gsub(/%/, "%25", title); gsub(/:/, "%3A", title); gsub(/,/, "%2C", title)
        print "::error title=" title "::" substr(message, 1, 4000)
    }
    name = ""
}
{ sub(/\r$/, "") }
/^---- .* stdout ----$/ {
    flush()
    name = $0; sub(/^---- /, "", name); sub(/ stdout ----$/, "", name)
    message = ""
    next
}
/^failures:$/ || /^test result:/ { flush(); next }
name != "" { line = $0; gsub(/%/, "%25", line); message = message line "%0A" }
END { flush() }
