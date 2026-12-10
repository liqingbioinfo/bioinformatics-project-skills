# Git SOP · laptop, GitHub and HPC

How code and documentation move between your **laptop**, the **GitHub repository** and the **HPC**, and how to connect
an HPC account to GitHub once. Slides: [`GitHub_CLI_HPC.pptx`](GitHub_CLI_HPC.pptx).

![File flows between the local computer, the GitHub repo and the HPC](1.png)

| Place | What lives there | How it connects |
|---|---|---|
| **Local computer** | Laptop, README and documentation edits, GitHub Desktop; AI-assisted editing happens here | `Push origin` sends commits to GitHub; `Fetch` / `Pull origin` brings them back |
| **GitHub repo** | The shared copy (`github.com/USERNAME/REPOSITORY`) | Hub: laptop and HPC never talk to each other directly |
| **HPC** | Linux server, analysis scripts, a local Git repository (working copy) | `git pull --ff-only` brings GitHub changes in; `git push` sends HPC commits out |

**Rule of thumb:** the repository holds **code, configs and documentation only**. Research data, genotypes, results and
credentials stay in approved storage outside Git.

## 1. One-time setup: connect the HPC to GitHub

You need a GitHub account, HPC terminal access, a browser on your own computer, and an SSH key on the HPC (or create one
with `ssh-keygen -t ed25519`).

1. **Install GitHub CLI** on the HPC (use your existing Conda environment if you have one):
   ```bash
   conda install -c conda-forge gh -y
   gh --version
   ```
2. **Start authentication** in the HPC terminal:
   ```bash
   gh auth login --hostname github.com --git-protocol ssh --web
   ```
   Choose your SSH **public** key (for example `~/.ssh/id_ed25519.pub`) and give it a descriptive title such as `ACCRE`.
   An existing key on GitHub can be reused. Upload only the public key, never the private one.
3. **Authorize in your own browser.** The terminal shows a one-time code; keep it open, go to
   `github.com/login/device` on your computer, enter the code, and confirm you are signed in to the intended account.
4. **Recognise success:** the output ends with `Authentication complete`, `Configured git protocol` and
   `Logged in as YOUR_USERNAME`. Clipboard or browser warnings are expected on a headless server. A warning that a
   credential is stored in **plain text** is different: protect that file and follow your institution's policy.
5. **Verify:**
   ```bash
   gh auth status
   ssh -T git@github.com
   ```

## 2. Start a project

Create a private project from your template repository and clone it on the HPC:
```bash
cd /path/to/projects
gh repo create OWNER/NEW_PROJECT --template OWNER/PROJECT_TEMPLATE --private --clone
```
(In the template repository, enable **Settings → General → Template repository** once.)

To bring existing scripts under version control, copy them into the clone, review, then commit:
```bash
cd /path/to/projects/NEW_PROJECT/src
cp -r /path/to/old_project/src/* .
cd ..
git add .
git status                  # check what is staged
git diff --cached           # read it
git commit -m "Add active analysis code"
git push
```

## 3. Everyday workflow

Both computers use the **same branch**. Save or commit local work before pulling.

**Laptop → HPC** (README, documentation, AI-assisted edits):
1. Laptop, GitHub Desktop: edit and save → *Review changes* → commit to the current branch → **Push origin**.
2. HPC:
   ```bash
   cd /path/to/projects/NEW_PROJECT
   git status
   git pull --ff-only
   ```

**HPC → laptop** (analysis code changed on the cluster):
1. HPC:
   ```bash
   git status
   git add <files>
   git commit -m "Describe the change"
   git push
   ```
2. Laptop, GitHub Desktop: **Fetch origin**, then **Pull origin**.

`--ff-only` makes the pull stop instead of creating a surprise merge. If it says it cannot fast-forward, both sides
changed the same branch: commit or stash your work, pull on the side that is behind, resolve any conflict, push, then
pull on the other side. Do not force-push.

## 4. Good habits

- **Keep credentials private:** never share tokens, device codes or private SSH keys, and never commit them.
- **Keep research data out of GitHub:** use approved storage; run `git status` and `git diff --cached` before every
  commit, and add data folders (`results/`, genotypes, `*.csv`, `*.db`) to `.gitignore`.
- **Document and verify:** record software versions, parameters and analytical decisions in the repository; when in
  doubt, rerun the analysis.
