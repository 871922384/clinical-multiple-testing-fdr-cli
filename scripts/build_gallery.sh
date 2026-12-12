#!/usr/bin/env bash
# Regenerate gallery/ and fail if anything else changes.
set -euo pipefail
cd "$(dirname "$0")/.."
python3 scripts/build_gallery.py
