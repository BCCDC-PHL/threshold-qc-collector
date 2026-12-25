from dataclasses import dataclass, field
from pathlib import Path

import qc_collector_core


@dataclass(kw_only=True)
class Config(qc_collector_core.Config):
    """
    Application config.

    :param run_parent_dirs: Directories that contain sequencing run directories, which is where the run-level QC checks are.
    :type run_parent_dirs: list[Path]
    """
    run_parent_dirs: list[Path] = field(default_factory=list)

    def __post_init__(self) -> None:
        """
        Convert values from the config file to the right types, and make paths absolute.

        :return: None
        :rtype: None
        :raises ValueError: If a value is invalid.
        """
        super().__post_init__()
        if not isinstance(self.run_parent_dirs, list):
            raise ValueError("run_parent_dirs must be a list")
        self.run_parent_dirs = [Path(run_parent_dir).absolute() for run_parent_dir in self.run_parent_dirs]


def load_config(path: str) -> Config:
    """
    Load the config file.

    :param path: Path to the config file.
    :type path: str
    :return: Application config.
    :rtype: Config
    """
    return qc_collector_core.load_config(path, Config)
