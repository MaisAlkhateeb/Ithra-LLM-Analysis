#!/usr/bin/env bash
# Publish only the approved source files. No original .git directory is used.
set -euo pipefail
umask 077
export LC_ALL=C
die() { printf 'Stopped. %s\n' "$*" >&2; exit 1; }
usage() {
  printf '%s\n' 'bash server/publish.sh [--dry-run | --publish [--first-empty] | --publish-reviewed TREE]'
}
action=dry
first_empty=0
case "${1:---dry-run}" in
  --dry-run) [[ $# -le 1 ]] || { usage; exit 2; } ;;
  --publish-reviewed)
    [[ $# == 2 && $2 =~ ^[0-9a-f]{40}$ ]] || { usage; exit 2; }
    action=reviewed
    approved_tree=$2 ;;
  --publish)
    action=publish
    if [[ $# == 2 && $2 == --first-empty ]]; then first_empty=1
    elif [[ $# != 1 ]]; then usage; exit 2; fi ;;
  --help|-h) usage; exit 0 ;;
  *) usage; exit 2 ;;
esac
(( BASH_VERSINFO[0] > 4 || (BASH_VERSINFO[0] == 4 && BASH_VERSINFO[1] >= 4) )) || die 'Use Bash 4.4 or newer.'
command -v git >/dev/null || die 'Git is required.'
unset CDPATH
root=$(cd -P -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd -P)
owner=MaisAlkhateeb
repo=$owner/Ithra-LLM-Analysis
url=https://github.com/$repo.git
marker="Ithra R managed source snapshot v1 | $repo"
list=config/code_files.txt
# Make an isolated repository. Never read the working project's index or remotes.
tmp=$(mktemp -d "${TMPDIR:-/tmp}/ithra-code.XXXXXXXX")
tmp=$(cd -P -- "$tmp" && pwd -P)
cleanup() { rm -rf -- "$tmp"; }
trap cleanup EXIT
trap 'exit 130' INT HUP TERM
unset GIT_DIR GIT_WORK_TREE GIT_INDEX_FILE GIT_OBJECT_DIRECTORY GIT_COMMON_DIR
unset GIT_ALTERNATE_OBJECT_DIRECTORIES GIT_CONFIG GIT_CONFIG_COUNT GIT_CONFIG_PARAMETERS
unset GIT_TEMPLATE_DIR GIT_EXEC_PATH GIT_SSL_NO_VERIFY GIT_TRACE GIT_TRACE_CURL GIT_CURL_VERBOSE
unset GH_DEBUG GH_REPO
export GIT_CONFIG_NOSYSTEM=1 GIT_CONFIG_GLOBAL=/dev/null GIT_TERMINAL_PROMPT=0
export GH_HOST=github.com GH_PROMPT_DISABLED=1 GH_NO_UPDATE_NOTIFIER=1
mkdir "$tmp/empty"
git init --quiet --template="$tmp/empty" "$tmp/stage"
cd "$tmp/stage"
safe_git() {
  git -c core.hooksPath="$tmp/empty" -c protocol.allow=never -c protocol.https.allow=always \
      -c http.followRedirects=false -c credential.helper= \
      -c 'credential.https://github.com.helper=!gh auth git-credential' "$@"
}
allow_path() {
  case "$1" in
    README.md|.gitignore|.ithra-managed|Ithra.Rproj|run.R|install.R|start.R|\
    server/stage.slurm|config/regions.csv|config/columns.csv|config/code_files.txt|\
    docs/publishing.md|docs/server.md) return 0 ;;
    *) [[ $1 =~ ^(R|tests)/[A-Za-z0-9_][A-Za-z0-9_-]*\.R$ || \
          $1 =~ ^server/[A-Za-z0-9_][A-Za-z0-9_-]*\.sh$ ]] ;;
  esac
}
regular() {
  [[ ! -L $root/${1%/*} && ! -L $root/$1 && -f $root/$1 ]] ||
      die "Missing or linked file: $1"
}
regular "$list"
cp -- "$root/$list" "$tmp/list"
# A NUL can be silently skipped by the shell's read builtin.
tr -d '\000' < "$tmp/list" | cmp -s "$tmp/list" - || die 'Binary manifest.'
declare -A seen=()
paths=()
while IFS= read -r f || [[ -n $f ]]; do
  f=${f%$'\r'}
  [[ -n $f && $f != '#'* ]] || continue
  allow_path "$f" || die "Path outside the publication policy: $f"
  [[ ! -v "seen[$f]" ]] || die "Duplicate path: $f"
  regular "$f"
  seen[$f]=1
  paths+=("$f")
  mkdir -p -- "$(dirname -- "$f")"
  cp -- "$root/$f" "$f"
  [[ -s $f && $(wc -c < "$f") -le 524288 ]] || die "Empty or oversized source: $f"
  tr -d '\000' < "$f" | cmp -s "$f" - || die "Binary input: $f"
  # Supplemental checks. Review every source file for values pasted into code.
  if grep -Eiq '(github_pat_|gh[pousr]_)[A-Za-z0-9_]{18,}|BEGIN ([A-Z]+ )?PRIVATE KEY|https://[^/[:space:]]+:[^/[:space:]]+@|(^|[[:space:]])(GH_TOKEN|GITHUB_TOKEN|AWS_SECRET_ACCESS_KEY)=[^[:space:]]+' "$f"; then
    die "Possible embedded credential in $f"
  fi
  mode=100644
  if [[ $f == server/*.sh || $f == server/stage.slurm ]]; then mode=100755; fi
  object=$(safe_git hash-object -w --no-filters -- "$f")
  safe_git update-index --add --cacheinfo "$mode,$object,$f"
done < "$tmp/list"
for f in .ithra-managed config/code_files.txt config/regions.csv config/columns.csv server/publish.sh; do
  [[ -v "seen[$f]" ]] || die "Required file missing from manifest: $f"
done
cmp -s "$tmp/list" "$list" || die 'The manifest changed during validation.'
printf '%s\n' "$marker" | cmp -s .ithra-managed - || die 'Unexpected local management marker.'
check_map() {
  awk -v header="$2" 'NR==1 {sub(/\r$/, ""); if ($0 != header) bad=1}
                        END {exit (bad || NR!=51)}' "$1" || die "Unexpected mapping layout: $1"
}
check_map config/regions.csv 'Country,Region'
check_map config/columns.csv 'Group,Construct,Column,Field'
tree=$(safe_git write-tree)
printf 'Code-only source project %s\nApproved files %d\nSnapshot %s\n' "$repo" "${#paths[@]}" "$tree"
safe_git ls-files
if [[ $action == dry ]]; then
  echo 'Local dry run complete. No network access or upload.'
  exit 0
fi

# The automatic launcher can only publish to a private destination. Public
# publication requires the exact snapshot displayed by a previous dry run.
if [[ $action == reviewed ]]; then
  [[ $tree == "$approved_tree" ]] || die 'The approved snapshot differs. Check the source manifest again.'
fi
command -v gh >/dev/null || die 'Install GitHub CLI on the login node.'
verify_account() {
  [[ $(gh api user --jq .login) == "$owner" ]] || die "Sign in to github.com as $owner."
}
repo_info() {
  gh api "repos/$repo" --jq '[.full_name,.visibility,.private,.archived,.fork,.permissions.push,.id,.default_branch] | @tsv'
}
check_info() {
  local full visibility private archived fork push id branch
  IFS=$'\t' read -r full visibility private archived fork push id branch <<< "$1"
  if [[ $action == reviewed ]]; then
    [[ $id == 1509452504 && $visibility == public && $private == false && $branch == main ]] ||
       die 'Reviewed publication is limited to the original public project.'
  else
    [[ $visibility == private && $private == true ]] || die 'Automatic publication requires a private repository.'
  fi
  [[ $full == "$repo" && $archived == false &&
     $fork == false && $push == true && $id =~ ^[0-9]+$ ]] || die 'Repository identity, visibility or permission check failed.'
  if [[ -n ${repo_id:-} ]]; then
    [[ $repo_id == "$id" ]] || die 'Repository identity changed during validation.'
  fi
  repo_id=$id
  default_branch=$branch
}
verify_account
created=0
if ! metadata=$(repo_info 2>"$tmp/api_error"); then
  [[ $action != reviewed ]] || die 'Existing public repository is unavailable.'
  grep -Fq '(HTTP 404)'  "$tmp/api_error" || die 'Repository lookup failed. Check authentication and connectivity.'
  (( first_empty == 0 )) || die 'The empty-repository option requires an existing repository.'
  gh repo create "$repo" --private
  created=1
  metadata=$(repo_info) || die 'Could not verify the newly created repository.'
fi
check_info "$metadata"
refs=$(safe_git ls-remote --refs "$url") || die 'Could not read remote refs.'
parents=()
old=
if [[ -z $refs ]]; then
  [[ $action != reviewed ]] || die 'Expected the existing main branch.'
  (( created || first_empty )) || die 'Existing empty repository. Use --publish --first-empty for its first snapshot.'
else
  (( !created && !first_empty )) || die 'A branch or tag exists. The first snapshot was cancelled.'
  [[ $default_branch == main ]] || die 'Unexpected default branch.'
  old=$(printf '%s\n' "$refs" | awk '$2=="refs/heads/main" {print $1}')
  [[ $old =~ ^[a-f0-9]{40}$ ]] || die 'Missing main branch.'
  safe_git fetch --quiet --no-tags --no-recurse-submodules --depth=1 "$url" refs/heads/main
  [[ $(safe_git rev-parse FETCH_HEAD) == "$old" ]] || die 'Remote changed. Review and try again.'
  safe_git show "$old:.ithra-managed" | cmp -s .ithra-managed - || die 'The target is not managed by this publisher.'
  safe_git ls-tree -rz "$old" > "$tmp/tracked"
  while IFS= read -r -d '' entry; do
    f=${entry#*$'\t'}
    [[ $entry == '100644 blob '* || $entry == '100755 blob '* ]] || die 'Unexpected remote object type.'
    allow_path "$f" && [[ -v "seen[$f]" ]] || die 'Remote files outside this manifest. No deletion attempted.'
  done < "$tmp/tracked"
  if [[ $(safe_git rev-parse "$old^{tree}") == "$tree" ]]; then echo 'Already up to date.'; exit 0; fi
  if [[ $action == reviewed ]]; then
    [[ $old == 5113bf188a29c4938296746657b935a8987ca1cb ]] ||
      die 'The public branch changed since this revision was prepared. Review new commits first.'
  fi
  [[ $(safe_git log -1 --format=%s "$old") == 'Update managed Ithra R source' ]] ||
    die 'The last change was outside this publisher. Review it before updating.'
  parents=(-p "$old")
fi
export GIT_AUTHOR_NAME=$owner GIT_COMMITTER_NAME=$owner
export GIT_AUTHOR_EMAIL=$owner@users.noreply.github.com GIT_COMMITTER_EMAIL=$owner@users.noreply.github.com
commit=$(safe_git commit-tree "$tree" "${parents[@]}" -m 'Update managed Ithra R source')
verify_account
metadata=$(repo_info) || die 'Unable to repeat the privacy check.'
check_info "$metadata"
if [[ -n $old ]]; then [[ $default_branch == main ]] || die 'Default branch changed.'; fi
[[ $(safe_git ls-remote --refs "$url") == "$refs" ]] || die 'Remote changed during publication. Review it first.'
safe_git push "$url" "$commit:refs/heads/main"
[[ $(safe_git ls-remote "$url" refs/heads/main | cut -f1) == "$commit" ]] || die 'Please verify main manually.'
check_info "$(repo_info)"
printf 'Verified main at %s\nhttps://github.com/%s\n' "$commit" "$repo"
