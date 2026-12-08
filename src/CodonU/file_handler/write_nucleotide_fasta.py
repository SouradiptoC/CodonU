import sys
from pathlib import Path

from Bio.SeqIO import write

from ..config.codonu_logger import get_logger
from ..extractor import extract_cds, extract_cds_lst
from ..file_handler import get_gb
from ..file_handler.internal_comp import is_file, is_file_empty

logger = get_logger()


def write_nucleotide_fasta(accession_id: str, file_path: Path):
    """
    Creates a fasta file of nucleotides if not exists previously or is empty

    :param accession_id: Accession id of organism
    :param file_path: Intended file path
    """
    records = get_gb(accession_id)
    cds_feature_lst = extract_cds_lst(records)

    try:
        if not is_file(file_path) or is_file_empty(file_path):
            with open(file_path, 'w') as out_file:
                cds_lst = [extract_cds(records, cds_feature) for cds_feature in cds_feature_lst]
                write(cds_lst, out_file, 'fasta')
                logger.info(f"Nucleotide file can be found at: {file_path.resolve()}")
    except Exception as e:
        logger.error(e)
        sys.exit(1)