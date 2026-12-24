# Source publication

The destination is `MaisAlkhateeb/Ithra-LLM-Analysis`. The existing repository was public when this revision was prepared. The automatic publisher accepts private repositories only. Use `--no-publish` for normal analysis runs. Never put a survey workbook, a result file or a credential in the public project.

## 1. Check the files locally

From any directory, replace the example project path with your extracted folder. You need Bash 4.4 or later, Git and standard Linux command-line utilities.

```bash
project="$HOME/Ithra_R"
bash "$project/server/publish.sh" --dry-run
```

Check the printed list and review the contents of every approved file before uploading. A renamed text file, copied result or pasted credential can look like valid source. Keep source-only documentation in the approved files. Keep participant data, private meeting notes, codebooks, output tables, figures, logs, caches and all fitted models off GitHub.

`config/code_files.txt` lists one exact path per line relative to the project. Wildcards and directories are rejected. Only approved R files, server scripts, project metadata, the publication and server guides and two mapping files are allowed. Those mappings describe column names and the country groups. The script checks both layouts, rejects links, binary files, duplicate names and common embedded credential patterns, and stages its own isolated snapshot. Local Git history is never imported.

## 2. Check the account on the login node

Use a trusted login node permitted to reach GitHub. Authenticate with the GitHub CLI interactively if necessary. Never put credentials in the script, manifest or a batch job.

```bash
gh auth login --hostname github.com --web --git-protocol https
gh api --hostname github.com user --jq .login
```

If already signed in, run only the second command. It must print `MaisAlkhateeb`. The account needs push permission for the target repository.

## 3. Choose one publication command

**Update the existing public repository with a reviewed snapshot**

Only use this option with a reviewed source tree. Substitute the 40-character Snapshot printed by the dry run. The script limits this action to the original repository ID and the reviewed base commit. It checks the snapshot again, refuses unrelated upstream changes and never changes repository visibility.

```bash
bash "$project/server/publish.sh" --publish-reviewed SNAPSHOT_FROM_DRY_RUN
```

**Create a missing private repository or update a previously managed one**

```bash
bash "$project/server/publish.sh" --publish
```

**First publication into a private repository already created on GitHub with no branches or tags**

```bash
bash "$project/server/publish.sh" --publish --first-empty
```

An initial README, licence or ignore file creates a commit and makes the repository nonempty. The empty-repository command refuses that case. Never delete existing work to bypass this check. Review an existing unmanaged repository separately.

## 4. Confirm the publication

Check the verified commit ID, the files on `main` and the intended visibility in GitHub. Later publications preserve history and only advance a managed `main` branch. The publisher verifies the owner, visibility, repository ID and remote state. It rejects a missing marker, unlisted tracked files or an unexpected preceding commit. Review any changes made by collaborators before trying again. An identical snapshot requires no new commit.

If a connection fails after creation, first check GitHub. If the private repository is still completely empty, use the empty-repository command. If the snapshot reached GitHub, a normal publication will recognise the existing files. No analysis script invokes this publisher.
