# IntelligentLigPrep 1.0.0 — GitHub and Hugging Face deployment

## Important changes made in this deployment-ready copy

- Hugging Face Docker Space metadata was added to the top of `README.md` (`sdk: docker`, `app_port: 7860`).
- Docker's default `PORT` was changed to `7860` for Hugging Face Spaces. Render still supplies its own `$PORT`, which overrides this default.
- `.gitignore` now excludes local caches, Python/test artifacts and environment files.
- The scripts never ask you to paste a token into source code.

## 0. Extract and inspect

Use this folder as the project root. Run local tests before publishing:

```bash
python -m pytest -m "not network" -v
```

Check that no `.env`, API token, private key, personal data, local report, or unwanted cache is in the folder. The ChEMBL cache is deliberately excluded from publishing.

## 1. Choose a software license

Add a real `LICENSE` file before publishing publicly. Choose the terms deliberately (for example, MIT only if you are comfortable allowing reuse under MIT). Do not publish without deciding this.

## 2. Publish to GitHub

Install Git and GitHub CLI (`gh`), then authenticate without putting a token in a command:

```bash
 gh auth login
 gh auth status
```

From this project folder:

```bash
chmod +x publish_github.sh
./publish_github.sh
```

The script targets `rihabmahjoub/IntelligentLigPrep`, asks whether the repository should be public, refuses to push over a non-empty remote, pushes `main`, and creates/pushes tag `v1.0.0`. If you want to set visibility non-interactively, use `GITHUB_VISIBILITY=public` or `GITHUB_VISIBILITY=private` before running it.

If the GitHub repository already exists and contains files, stop and reconcile/clone its history first; the script intentionally will not force-push or overwrite existing history.

## 3. Authenticate to Hugging Face

Install/update the Hub client and log in interactively:

```bash
python -m pip install --upgrade huggingface_hub
hf auth login
hf auth whoami
```

Use a **write** token for the `StructBioinfo` Space. Do not paste it into Python, shell scripts, Git remotes, or this chat. If your token is already stored with `hf auth login`, the Python script will use that login.

## 4. Preview the Hugging Face replacement

From this project folder:

```bash
python replace_hf_space.py --folder .
```

This is a dry run; it does not modify the Space.

## 5. Replace the old Space files and upload this version

Only after reviewing the preview:

```bash
python replace_hf_space.py --folder . --apply
```

The script targets exactly `StructBioinfo/intelligent_ligand_preparation`, checks that you are authenticated and have access, displays the number of existing remote files, and requires you to type the full repo ID. It replaces the old tracked repository files with this project. Hugging Face repository metadata/secrets/settings are not deleted by this file upload. The `.gitattributes` file is preserved by the Hub upload mechanism.

## 6. Verify the Space

Open:

https://huggingface.co/spaces/StructBioinfo/intelligent_ligand_preparation

Wait for the Docker build to finish. Check **Build logs** and **Container logs**. The app should listen on port `7860`; `/health` should return a healthy response. Test:

- Aspirin: `CHEMBL25`
- Imatinib: `CHEMBL941`
- Imatinib mesylate: `CHEMBL1642`
- Ethane: `CC` (planarity and intramolecular clash checks should be `NOT ASSESSED` where appropriate)
- Invalid SMILES: should produce a controlled validation error

Download one PDBQT and one JSON report from the deployed app and compare them with the local behaviour.

## 7. Security reminders

- Never share either token in chat or commit it to Git.
- Use separate tokens with minimum required scopes: GitHub repository contents write; Hugging Face Space write.
- If a token was ever committed or exposed, revoke it and create a replacement.
- The upload script excludes `.env*`, `chembl_cache.json`, logs, bytecode, virtual environments and test caches.
