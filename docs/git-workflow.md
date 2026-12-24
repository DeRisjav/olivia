# Working with git and GitHub

OLIVIA lives in a git repository on GitHub. GitHub keeps the full history of every change, and `pip` installs
from it directly, so there are no zip files to pass around. This page covers everything you need: the one-time
set-up, the daily cycle (pull → branch → change → commit → push → merge), versions, and fixing common mistakes.

## Words used here

| word | meaning |
|---|---|
| repository (repo) | the project folder plus its full history (`.git/`) |
| clone | your local copy of the GitHub repository |
| commit | a saved snapshot of the files, with a message saying what changed |
| branch | a named line of commits; `main` is the official one |
| push / pull | send your commits to GitHub / fetch GitHub's commits into your clone |
| pull request (PR) | a request on GitHub to merge a branch into `main`; the tests run on it |
| tag | a permanent name for one commit, used for versions (`v3.0.0`) |

## One-time set-up (in WSL)

```bash
sudo apt update && sudo apt install -y git gh
git config --global user.name  "Your Name"
git config --global user.email "you@example.org"      # the address of your GitHub account
git config --global init.defaultBranch main
git config --global pull.rebase false
```

<a id="ssh-keys"></a>

### Logging in to GitHub

The simplest way is the GitHub command-line tool, which sets up the credentials for git as well:

```bash
gh auth login        # GitHub.com → SSH → generate a new key → log in with a web browser
gh auth status       # check
```

`gh` creates an SSH key (`~/.ssh/id_ed25519`), uploads it to your account and stores the login. From then on
`git clone git@github.com:...`, `git push` and `pip install "olivia @ git+ssh://git@github.com/..."` work without a
password. To do it by hand instead: `ssh-keygen -t ed25519 -C "you@example.org"`, then paste the content of
`~/.ssh/id_ed25519.pub` in GitHub → Settings → SSH and GPG keys → New SSH key, and test with `ssh -T git@github.com`.

Never put a password or personal access token in a command, a script, a configuration file or a URL that you share.

## Creating the GitHub repository (done once, by the owner)

From the folder that contains the OLIVIA files (already a git repository with its first commit):

```bash
cd ~/code/olivia
gh repo create olivia --private --source . --remote origin --push
git push origin --tags
```

`--private` keeps it visible only to you and the collaborators you invite (GitHub → repository → Settings →
Collaborators). Use `--public` if you want anyone to be able to install it. You can change this later in Settings.

## Daily cycle

```bash
cd ~/code/olivia
git switch main && git pull            # 1. start from the latest main
git switch -c add-imaging-data         # 2. a branch for this change
# ... edit files ...
pytest -q                              # 3. tests pass
git status                             # what changed
git diff                               # the changes line by line
git add -A                             # 4. stage everything
git commit -m "Relative astrometry: reader and likelihood term"
git push -u origin HEAD                # 5. send the branch to GitHub
gh pr create --fill                    # 6. open a pull request (or use the link that git push prints)
gh pr checks                           #    wait for the tests
gh pr merge --squash --delete-branch   # 7. merge into main
git switch main && git pull            # 8. back to the updated main
```

Small fixes made alone can also be committed directly on `main` and pushed (`git push`); branches and pull requests
are worth it whenever a change takes more than one sitting or someone else should look at it.

Good commit messages say what changed and why in the first line (≤ 72 characters), e.g. "HGCA: use EDR3 window
epochs (fixes bias for long periods)".

## Using the code on another computer

* To **run** OLIVIA only: `pip install "olivia[all] @ git+ssh://git@github.com/DeRisjav/olivia.git"`;
  update with the same command plus `--upgrade` (or `--force-reinstall` for the same version number).
* To **change** it: clone and install editable (see [installation.md](installation.md)); then `git pull` brings in
  the latest version and your installed package follows immediately.

## Versions

Each release is a tag, e.g. `v3.0.0` (see [developer-guide.md](developer-guide.md#releasing-a-version)).

```bash
git tag                                # list versions
git switch --detach v3.0.0             # look at an old version (git switch main to return)
pip install "olivia @ git+ssh://git@github.com/DeRisjav/olivia.git@v3.0.0"   # install exactly that version
git log --oneline v3.0.0..main         # what changed since 3.0.0
```

For reproducibility, write the version (or the commit, `git rev-parse --short HEAD`) into your paper's
methods/notes. OLIVIA writes its version into every chain file.

## Fixing mistakes

| situation | command |
|---|---|
| undo changes to a file you have not committed | `git restore path/to/file.py` |
| unstage a file (keep the changes) | `git restore --staged path/to/file.py` |
| change the message of the last commit (not yet pushed) | `git commit --amend -m "better message"` |
| add a forgotten file to the last commit (not yet pushed) | `git add file && git commit --amend --no-edit` |
| undo a pushed commit | `git revert <commit>` (makes a new commit that reverses it; history stays intact) |
| put work aside to switch branch | `git stash`, later `git stash pop` |
| `git pull` reports a conflict | open the files listed by `git status`, keep the right lines between `<<<<<<<` and `>>>>>>>`, remove the markers, then `git add` the files and `git commit` |
| see who changed a line and when | `git blame src/olivia/model.py` |
| find which commit broke something | `git bisect start; git bisect bad; git bisect good v3.0.0` and follow the prompts |

## What is not in the repository

`.gitignore` keeps run outputs (`runs/`, `*_chain.fits`, figures), data files, caches and local settings out of
git. Keep data and results in your data/campaign folders (configured in the settings file), not inside the code
folder. Large files do not belong in git; share them through your usual storage.
