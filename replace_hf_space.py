#!/usr/bin/env python3
"""Replace the contents of the configured Hugging Face Space with this project folder.

Authentication: run `hf auth login` first. Never paste tokens into this script.
The script previews the replacement and requires typing the exact repo ID.
"""
from pathlib import Path
import argparse
import sys

from huggingface_hub import HfApi

REPO_ID = "StructBioinfo/intelligent_ligand_preparation"
IGNORE = [
    ".git/**", "**/.git/**", ".venv/**", "**/.venv/**", "venv/**", "**/venv/**",
    "__pycache__/**", "**/__pycache__/**", ".pytest_cache/**", "**/.pytest_cache/**",
    ".mypy_cache/**", "**/.mypy_cache/**", ".ruff_cache/**", "**/.ruff_cache/**",
    ".env", ".env.*", "**/.env", "**/.env.*", "chembl_cache.json", "**/chembl_cache.json",
    "*.pyc", "**/*.pyc", "*.log", "**/*.log",
]

def local_files(root: Path):
    files=[]
    for p in root.rglob("*"):
        if not p.is_file():
            continue
        rel=p.relative_to(root).as_posix()
        if any(p.match(pattern) for pattern in IGNORE):
            continue
        if ".git" in p.parts or "__pycache__" in p.parts or ".pytest_cache" in p.parts:
            continue
        if p.name == "chembl_cache.json" or p.name.startswith(".env") or p.suffix == ".pyc" or p.suffix == ".log":
            continue
        files.append(rel)
    return sorted(files)

def main():
    parser=argparse.ArgumentParser(description="Replace old files in the IntelligentLigPrep HF Space.")
    parser.add_argument("--folder", default=".", help="Path to the final IntelligentLigPrep project folder (default: current directory).")
    parser.add_argument("--apply", action="store_true", help="Actually replace remote files. Without this flag, only preview.")
    args=parser.parse_args()
    root=Path(args.folder).expanduser().resolve()
    if not (root/"app.py").is_file() or not (root/"Dockerfile").is_file() or not (root/"README.md").is_file():
        sys.exit(f"ERROR: {root} does not look like the IntelligentLigPrep project root (app.py, Dockerfile, README.md required).")
    files=local_files(root)
    if not files:
        sys.exit("ERROR: no uploadable files found.")
    if not args.apply:
        print(f"DRY RUN — local folder: {root}")
        print(f"Target Space: {REPO_ID}")
        print(f"Files to upload: {len(files)}")
        print("First files:")
        for f in files[:25]: print("  ", f)
        print("\nNo remote changes made. Re-run with --apply to replace the Space contents.")
        return

    print("This operation deletes the old tracked files in the target Space and uploads the new project in its place.")
    print("The .gitattributes file is preserved by the Hub upload mechanism; Space settings/secrets are not changed.")
    typed=input(f"To proceed, type exactly '{REPO_ID}': ").strip()
    if typed != REPO_ID:
        sys.exit("Confirmation did not match. Nothing uploaded.")

    api=HfApi()
    who=api.whoami()
    print(f"Authenticated to Hugging Face as: {who.get('name', 'unknown')}")
    api.repo_info(repo_id=REPO_ID, repo_type="space")  # verify existence/access before mutation
    old=api.list_repo_files(repo_id=REPO_ID, repo_type="space")
    print(f"Remote tracked files currently present: {len(old)}")

    # Delete all old paths and upload the new tree in the same upload workflow.
    # The Hub preserves .gitattributes; ignore_patterns explicitly prevents local secrets/cache from uploading.
    info=api.upload_folder(
        folder_path=str(root),
        repo_id=REPO_ID,
        repo_type="space",
        commit_message="Replace Space with IntelligentLigPrep 1.0.0",
        delete_patterns=["*", "**/*"],
        ignore_patterns=IGNORE,
    )
    print("\nUpload completed.")
    print(f"Commit: {getattr(info, 'commit_url', '(see Space history)')}")
    print(f"Space: https://huggingface.co/spaces/{REPO_ID}")
    print("Open the Space, wait for the Docker rebuild, then inspect Build and Container logs.")

if __name__ == "__main__":
    main()
