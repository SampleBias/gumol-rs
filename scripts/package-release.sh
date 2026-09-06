#!/usr/bin/env bash
set -euo pipefail

# Build a redistributable Gumol archive. Keeping LICENSE and AUTHORS beside the
# executable satisfies the BSD-3-Clause notice requirement for binary releases.

repo_root=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
version=${1:-$(sed -n '/^\[package\]/,/^\[/ s/^version = "\([^"]*\)"/\1/p' "$repo_root/Cargo.toml" | head -n 1)}
target=${2:-$(rustc -vV | sed -n 's/^host: //p')}
binary_name=gumol

case "$target" in
    *windows*) binary_name=gumol.exe ;;
esac

archive_name="gumol-${version}-${target}"
dist_dir="$repo_root/target/dist"
stage_dir="$dist_dir/$archive_name"

cargo build --manifest-path "$repo_root/Cargo.toml" --release --locked

rm -rf "$stage_dir"
mkdir -p "$stage_dir"
install -m 0755 "$repo_root/target/release/$binary_name" "$stage_dir/$binary_name"
install -m 0644 "$repo_root/LICENSE" "$stage_dir/LICENSE"
install -m 0644 "$repo_root/AUTHORS" "$stage_dir/AUTHORS"
install -m 0644 "$repo_root/README.md" "$stage_dir/README.md"

tar -C "$dist_dir" -czf "$dist_dir/$archive_name.tar.gz" "$archive_name"

# Fail packaging if legal/attribution materials ever go missing.
for required in "$binary_name" LICENSE AUTHORS README.md; do
    tar -tzf "$dist_dir/$archive_name.tar.gz" | grep -x "$archive_name/$required" >/dev/null
done

printf 'Created %s\n' "$dist_dir/$archive_name.tar.gz"
