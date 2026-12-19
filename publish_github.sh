#!/usr/bin/env bash
set -Eeuo pipefail

OWNER="rihabmahjoub"
REPO="IntelligentLigPrep"
VISIBILITY="${GITHUB_VISIBILITY:-}"   # set to public or private; otherwise prompt

if ! command -v git >/dev/null 2>&1; then echo "ERROR: git is not installed." >&2; exit 1; fi
if ! command -v gh >/dev/null 2>&1; then echo "ERROR: GitHub CLI (gh) is not installed. Install it first." >&2; exit 1; fi

gh auth status >/dev/null || { echo "Run: gh auth login"; exit 1; }

if [[ -z "$VISIBILITY" ]]; then
  read -r -p "Create GitHub repository as public? Type PUBLIC to confirm; anything else creates it private: " answer
  if [[ "$answer" == "PUBLIC" ]]; then VISIBILITY=public; else VISIBILITY=private; fi
fi
if [[ "$VISIBILITY" != public && "$VISIBILITY" != private ]]; then
  echo "GITHUB_VISIBILITY must be public or private." >&2; exit 2
fi
if [[ "$VISIBILITY" == public && ! -f LICENSE && ! -f LICENSE.md && ! -f LICENSE.txt ]]; then
  echo "STOP: no LICENSE file found. Choose and add a license before making the repository public."
  echo "You may run this script with GITHUB_VISIBILITY=private while you decide."
  exit 2
fi

# Avoid accidentally committing local secrets or runtime artifacts.
if grep -RInE --exclude='publish_github.sh' --exclude-dir=.git --exclude-dir=.venv --exclude-dir=venv --exclude-dir=__pycache__ --exclude-dir=.pytest_cache '(hf_[A-Za-z0-9]{20,}|github_pat_[A-Za-z0-9_]{20,}|ghp_[A-Za-z0-9]{20,})' . 2>/dev/null; then
  echo "STOP: token-like string found in tracked files. Review it before publishing." >&2
  exit 3
fi

if [[ ! -d .git ]]; then git init; fi
git branch -M main
git add -A
if ! git diff --cached --quiet; then
  git commit -m "IntelligentLigPrep 1.0.0"
else
  echo "No new changes to commit."
fi

REMOTE_URL="https://github.com/${OWNER}/${REPO}.git"
if gh repo view "${OWNER}/${REPO}" >/dev/null 2>&1; then
  echo "GitHub repository already exists: ${OWNER}/${REPO}"
  if git ls-remote --heads "$REMOTE_URL" | grep -q .; then
    echo "STOP: remote repository is not empty. Clone/merge it deliberately before pushing; this script will not overwrite remote history." >&2
    exit 4
  fi
else
  gh repo create "${OWNER}/${REPO}" "--${VISIBILITY}" --description "Reproducible ligand preparation and structural quality control workflow"
fi

if git remote get-url origin >/dev/null 2>&1; then
  git remote set-url origin "$REMOTE_URL"
else
  git remote add origin "$REMOTE_URL"
fi

git push -u origin main
if git rev-parse -q --verify 'refs/tags/v1.0.0' >/dev/null; then
  echo "Tag v1.0.0 already exists locally; not overwriting it."
else
  git tag -a v1.0.0 -m "IntelligentLigPrep 1.0.0"
fi
git push origin v1.0.0

echo
echo "Published: https://github.com/${OWNER}/${REPO}"
echo "Tag:       v1.0.0"
