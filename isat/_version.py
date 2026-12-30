"""Dynamic version resolution for ISAT."""


def _get_version() -> str:
    """Retrieve package version from CHANGELOG.md or installed metadata."""
    import re
    from pathlib import Path

    try:
        changelog_path = Path(__file__).parent.parent / "CHANGELOG.md"
        if changelog_path.exists():
            with open(changelog_path, "r", encoding="utf-8") as f:
                for line in f:
                    match = re.search(r"## \[v?([\d.]+)\]", line)
                    if match:
                        return match.group(1)
    except Exception:
        pass

    try:
        from importlib.metadata import PackageNotFoundError, version
        return version("isat")
    except (ImportError, PackageNotFoundError):
        pass

    return "0.3.0"


__version__ = _get_version()
