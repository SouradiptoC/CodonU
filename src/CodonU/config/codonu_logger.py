import logging
import logging.config
import sys
import traceback
from logging.handlers import TimedRotatingFileHandler
from pathlib import Path

import yaml
from platformdirs import user_log_path
from rich.logging import RichHandler
from rich.text import Text

_STDLIB_LOGGING_DIR = Path(logging.__file__).resolve().parent
_CURRENT_FILE = Path(__file__).resolve()

class DimLogHandler(logging.Handler):
    """Adds dim text showin complete path to log file"""
    def __init__(self, log_file: Path, console_handler: RichHandler, indent: int = 20) -> None:
        super().__init__(level=logging.ERROR)
        self.log_file = log_file
        self.console = console_handler.console
        self.indent = indent

    def emit(self, record: logging.LogRecord) -> None:
        try:
            msg = Text(f"{' ' * self.indent}Full error details are captured in {self.log_file}. Please check them for clarity.", style="dim")
            self.console.print(msg, highlight=False)
        except Exception:
            self.handleError(record)

class FullStackOnErrorFilter(logging.Filter):
    """Attaches full exception traceback or complete call stack to ERROR/CRITICAL records."""

    def filter(self, record: logging.LogRecord) -> bool:
        if record.levelno >= logging.ERROR:
            if record.exc_info is None:
                exc_info = sys.exc_info()
                if exc_info[0] is not None:
                    record.exc_info = exc_info

            if record.exc_info is None and not record.stack_info:
                frames = traceback.extract_stack()[:-1]
                filtered = [
                    f for f in frames
                    if not Path(f.filename).resolve().is_relative_to(_STDLIB_LOGGING_DIR)
                    and Path(f.filename).resolve() != _CURRENT_FILE
                ]
                record.stack_info = "Stack (most recent call last):\n" + "".join(
                    traceback.format_list(filtered)
                ).rstrip()

        return True

def __get_log_file() -> Path:
    """Gets log file path"""
    log_dir = user_log_path("CodonU", appauthor=False)
    log_dir.mkdir(parents=True, exist_ok=True)
    return log_dir / "CodonU_log"

def get_logger() -> logging.Logger:
    """Loads `logger_config.yml` and configure logger

    Returns:
        logging.Logger: CodonU custom logger
    """
    config_path: Path = Path(__file__).resolve().parent / "logger_config.yml"
    log_file = __get_log_file()

    with config_path.open("r", encoding='utf-8') as f:
        config = yaml.safe_load(f)

    config["handlers"]["rotating_file_handler"]["filename"] = str(log_file)

    logging.config.dictConfig(config)
    logger = logging.getLogger('CodonU')
    logger.addHandler(DimLogHandler(log_file, RichHandler()))
    
    for hndlr in logger.handlers:
        if isinstance(hndlr, TimedRotatingFileHandler):
            hndlr.addFilter(FullStackOnErrorFilter())

    return logger