"""The mdinterface version and source commit, for stamping written files."""

import json
import subprocess
import sys
from functools import lru_cache
from importlib import metadata
from pathlib import Path


def version():
    """Return the mdinterface version, read at call time to avoid stale metadata."""
    return getattr(sys.modules.get("mdinterface"), "__version__", "unknown")


@lru_cache(maxsize=None)
def commit():
    """
    Return the commit mdinterface runs from, or None if unknown.

    A git checkout gives its HEAD, with ``-dirty`` when tracked files differ
    from it; a pip install from a git URL gives the commit pip recorded.
    """
    root = Path(__file__).resolve().parents[2]
    try:
        top, head = _git(root, "rev-parse", "--show-toplevel", "HEAD").splitlines()
        if Path(top).resolve() == root:
            return head + ("-dirty" if _git(root, "status", "--porcelain", "--untracked-files=no") else "")
    except (OSError, ValueError, subprocess.SubprocessError):
        pass
    try:
        url = json.loads(metadata.distribution("mdinterface").read_text("direct_url.json") or "{}")
    except (metadata.PackageNotFoundError, OSError, ValueError):
        return None
    vcs = url.get("vcs_info") if isinstance(url, dict) else None
    return vcs.get("commit_id") if isinstance(vcs, dict) else None


def stamp():
    """Return ``"<version> (commit <12 characters>)"``, or the version alone."""
    sha = commit()
    return f"{version()} (commit {sha[:12]}{'-dirty' if sha.endswith('-dirty') else ''})" if sha else version()


def _git(root, *args):
    return subprocess.run(["git", "-C", str(root), *args], capture_output=True, text=True,
                          timeout=5, check=True).stdout.strip()
