import sys
import warnings
from urllib.error import URLError

from Bio import Entrez
from Bio.SeqIO import read
from Bio.SeqRecord import SeqRecord

from ..config.codonu_logger import get_logger
from ..cua_warnings import ApiWarning, EmailWarning

warnings.filterwarnings('ignore')

logger = get_logger()

def get_gb(accession_id: str) -> SeqRecord:
    """
    Gets the Sequence Record object from a given accession number

    :param accession_id: Provided accession number
    :return: The Sequence Record object
    :raises URLError: Propagates network error from `Entrez.efetch`.
    """
    if not Entrez.email:
        _warn = EmailWarning()
        logger.warning(_warn.msg)
    if not Entrez.api_key:
        _warn = ApiWarning()
        logger.warning(_warn.msg)

    logger.info(f"Retrieval started for organism bearing accession id: {accession_id}")
    try:
        handle = Entrez.efetch(db='nucleotide', id=accession_id, rettype='gb', retmode='text')
        record = read(handle, 'gb')
        logger.info(f"Genbank file of {record.annotations['source']} retrieved successfully")
        return record
    except URLError as e:
        logger.error(e)
        sys.exit(1)