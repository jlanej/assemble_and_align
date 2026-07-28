#!/usr/bin/env bash
# Initialize this directory as a git repository and make the first commit.
#
# Why this script exists: the session that generated these files ran with a
# sandbox grant covering the whole of ~/git, which contains many repositories.
# That put git protection into "coarse mode", where creating .git structures is
# blocked in every writable location — so the repo could be populated but not
# initialized. Run this once, locally, to put the tree under version control.
set -euo pipefail
cd "$(dirname "$0")/.."

if [ -d .git ]; then
  echo "Already a git repository. Nothing to do."
  exit 0
fi

git init -q
git add -A
git -c user.name="${GIT_AUTHOR_NAME:-$(git config user.name || echo 'Repo Owner')}" \
    -c user.email="${GIT_AUTHOR_EMAIL:-$(git config user.email || echo 'owner@localhost')}" \
    commit -q -m "Initial commit: assembly-to-reference alignment study

End-to-end study of assembly-to-reference alignment failure modes, with two
computational prototypes and five novel-method specifications.

Contents:
  report/       34-page cited review (207 claims, 145 verified primary sources)
  taxonomy/     34 canonical failure modes + merged claims + raw evidence
  spec/         5 method specs, validation plan, prioritized roadmap
  prototype1_*  a-priori per-locus resolvability model (AUC 0.975, 19,369 genes)
  prototype2_*  alignment-representation sensitivity sweep (32 settings x 3 callers)

Reference data (~4 GB) is not committed; fetch with scripts/fetch_data.sh."

echo "Initialized. $(git rev-list --count HEAD) commit, $(git ls-files | wc -l | tr -d ' ') files tracked."
git -c color.ui=always log --stat --oneline -1 | head -20
