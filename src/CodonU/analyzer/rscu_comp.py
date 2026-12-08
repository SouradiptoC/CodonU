import sys
from pathlib import Path

import pandas as pd
from Bio.SeqIO import parse

from ..analyzer.internal_comp import filter_reference, rscu
from ..config.codonu_logger import get_logger
from ..file_handler import make_dir
from ..file_handler.internal_comp import is_file_writeable

logger = get_logger()


def calculate_rscu(
    handle: str,
    genetic_code_num: int,
    min_len_threshold: int = 200,
    gene_analysis: bool = False,
    save_file: bool = False,
    file_name: Path = Path("RSCU_report"),
    folder_path: Path = Path("Report"),
) -> dict[str, float | dict[str, float]]:
    """
    Calculates rscu values for each codon

    :param handle: Handle to the file, or the filename as a string
    :param genetic_code_num: Genetic table number for codon table
    :param min_len_threshold: Minimum length of nucleotide sequence to be considered as gene
    :param gene_analysis: Option if gene analysis (True) or genome analysis (False) (optional)
    :param save_file: Option for saving the values in xlsx format (Optional)
    :param file_name: Intended file name (Optional)
    :param folder_path: Folder path where image should be saved (optional)
    :return: The dictionary containing codon and rscu value pairs if gene_analysis is false, otherwise the dictionary containing the gene name and the codon & rscu value pairs
    """
    try:
        _msg = "Starting RSCU computation"
        logger.info(f"{_msg} as gene analysis") if gene_analysis else logger.info(
            f"{_msg} as genome analysis"
        )
        records = parse(handle, "fasta")
        filtered_records = filter_reference(records, min_len_threshold, "nuc")
        if gene_analysis:
            rscu_dict = {}
            for record in filtered_records:
                rscu_dict.update(
                    {record.description: rscu([record.seq], genetic_code_num)}
                )
        else:
            sequences = [record.seq for record in filtered_records]
            rscu_dict = rscu(sequences, genetic_code_num)

        if save_file:
            name = file_name.with_suffix(".xlsx")
            make_dir(folder_path)
            file_path = folder_path / name
            if is_file_writeable(file_path):
                if gene_analysis:
                    df = pd.DataFrame.from_records(
                        [
                            (gene, codon, rscu_val)
                            for gene, rscu_vals in rscu_dict.items()
                            for codon, rscu_val in rscu_vals.items()
                        ],
                        columns=["Gene", "Codon", "RSCU_vals"],
                    )
                else:
                    df = pd.DataFrame.from_records(
                        [(codon, rscu_val) for codon, rscu_val in rscu_dict.items()],
                        columns=["Codon", "RSCU_vals"],
                    )
                df.to_excel(file_path, float_format="%.4f", columns=df.columns)
                print(f"The RSCU score file can be found at: {file_path.resolve()}")

        return rscu_dict
    except Exception as e:
        logger.error(e)
        sys.exit(1)
