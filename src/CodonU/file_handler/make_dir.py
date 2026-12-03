from pathlib import Path


def make_dir(path: Path) -> None:
    """
    Makes a directory if not present already

    :param path: Path of the directory
    """
    path.mkdir(parents=True, exist_ok=True)

