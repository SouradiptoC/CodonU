import os
import re
from pathlib import Path
from typing import Optional

from Bio import Entrez

from ..config.codonu_logger import get_logger
from ..cua_errors import FileNotEmptyError
from ..cua_warnings import ApiWarning, EmailWarning

logger = get_logger()


def set_entrez_email(email: Optional[str]) -> None:
    """
    Sets Bio.Entrez.email parameter to given email

    :param email: Email of user
    :raises EmailWarning: If no email is provided
    :raises ValueError: If invalid email is provided
    """
    try:
        _EMAIL_PATTERN = re.compile(r"^[^@\s]+@[^@\s]+\.[^@\s]+$")
        cleaned_email = email.strip() if email else ""

        if not cleaned_email:
            _warning = EmailWarning()
            logger.warning(_warning.msg)
            return

        if not bool(_EMAIL_PATTERN.match(cleaned_email)):
            _msg = f"Invalid email provided: {cleaned_email}"
            logger.error(_msg)
            raise ValueError(_msg)
        
        logger.info('Setting provided email to entrez.email')
        Entrez.email = email
    except Exception:
        pass


def set_entrez_api_key(api_key: Optional[str]) -> None:
    """
    Sets Bio.Entrez.api_key parameter to given api_key

    :param api_key: API key of the user
    :raises ApiWarning: If no API key is provided
    """
    if api_key:
        logger.info('Setting provided API key to entrez.api_key')
        Entrez.api_key = api_key
    else:
        _warning = ApiWarning()
        logger.warning(_warning.msg)


def is_file_empty(_path: Path) -> bool:
    """
    Checks if an existing file is empty

    :param path: Path to the file
    :return: True if empty else false
    :raises FileNotEmptyError: If the given file to write is not empty
    """
    # if os.stat(path).st_size == 0:
    if _path.stat().st_size == 0:
        return True
    else:
        dec = input(f"{_path.name} already exists. Want to re-write (y/n): ")
        if dec == 'y':
            return True
        raise FileNotEmptyError(_path)


def is_file(_path: Path) -> bool:
    """
    Checks if file exists or not

    :param path: Path to the file
    :return: True if exists else False
    """
    return _path.is_file()


def is_file_writeable(_path: Path) -> bool:
    if is_file(_path) and not is_file_empty(_path):
        flg = input(
            'Provided file not empty! Your action will result into completely changing the content of the file. Proceed [y/n]?: ')
        if flg in ['y', 'Y']:
            return True
        raise FileNotEmptyError(_path)
    else:
        return True
