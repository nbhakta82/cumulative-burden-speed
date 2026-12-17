#!/bin/bash
# Make a clean copy of the code for a Git repository, outside the synced project folder.
#
#   bash bench/make_repo.sh [DESTINATION]          default ~/cb-optimization-repo
#
# Copies the code, the documents, the reports and the time logs (including .gitignore). Leaves out the test tasks (data/workloads: deidentified
# patient-level ages) and every raw run output. Then initializes a Git repository with one commit.
set -euo pipefail
SRC="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DEST="${1:-$HOME/cb-optimization-repo}"
[ -e "$DEST/.git" ] && { echo "$DEST is already a repository; remove it or choose another folder" >&2; exit 1; }
mkdir -p "$DEST"
rsync -a --delete \
  --exclude 'data/workloads/' --exclude '__pycache__/' --exclude '.DS_Store' --exclude 'target/' \
  --exclude '*.f64' --exclude '*.pyc' --exclude '*.html' \
  "$SRC/" "$DEST/"
cd "$DEST"
git init -q -b main
git add -A
if [ -n "$(git config user.name || true)" ] && [ -n "$(git config user.email || true)" ]; then
  git commit -q -m "Cumulative burden: faster computation (first round)

Co-authored-by: Copilot <223556219+Copilot@users.noreply.github.com>"
  echo "Committed."
else
  echo "Files are staged but not committed: set your name and email first, then commit:"
  echo "  git -C \"$DEST\" config user.name \"Your Name\" && git -C \"$DEST\" config user.email you@example.org"
  echo "  git -C \"$DEST\" commit -m \"Cumulative burden: faster computation (first round)\""
fi
echo "Repository ready in $DEST: $(git ls-files | wc -l) files tracked or staged. Test tasks tracked: $(git ls-files data/workloads | tr '\n' ' ')"
