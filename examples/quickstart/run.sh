#!/usr/bin/env bash
set -eu

cd -- "$(dirname -- "$0")/../.."
example=examples/quickstart
read -r -a request < "$example/request.txt"

actual=$(mktemp)
trap 'rm -f -- "$actual"' EXIT
moon run --frozen cmd/main -- "${request[@]}" > "$actual"
diff -u --strip-trailing-cr "$example/expected_output.txt" "$actual"
printf '%s\n' 'OK: output matches expected_output.txt'
