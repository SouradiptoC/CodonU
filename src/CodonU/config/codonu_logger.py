import logging
import logging.config
from pathlib import Path

import yaml


def get_logger() -> logging.Logger:
    """Loads `logger_config.yml` and configure logger

    Returns:
        logging.Logger: CodonU custom logger
    """
    config_path: Path = Path(__file__).resolve().parent / "logger_config.yml"
    # make CodonU_Logs dir
    Path("CodonU_Logs").mkdir(parents=True, exist_ok=True)

    with config_path.open("r", encoding='utf-8') as f:
        config = yaml.safe_load(f)

    logging.config.dictConfig(config)
    return logging.getLogger('CodonU')