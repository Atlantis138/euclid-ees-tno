#!/bin/bash
# usage: note.sh "decision" "reason" -> appends a UTC-stamped row to changes.md
echo "| $(date -u '+%Y-%m-%d %H:%M') | $1 | $2 |" >> "$(dirname "$0")/../changes.md"
