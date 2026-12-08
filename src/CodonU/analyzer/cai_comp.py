import sys
from pathlib import Path
from warnings import filterwarnings

import pandas as pd
from Bio.Data.CodonTable import unambiguous_dna_by_id
from Bio.SeqIO import parse

from ..analyzer.internal_comp import cai, filter_reference
from ..config.codonu_logger import get_logger
from ..file_handler import make_dir
from ..file_handler.internal_comp import is_file_writeable

logger = get_logger()


def calculate_cai(
    handle: Path,
    genetic_code_num: int,
    min_len_threshold: int = 200,
    gene_analysis: bool = False,
    save_file: bool = False,
    file_name: Path = Path("CAI_report"),
    folder_path: Path = Path("Report"),
) -> dict[str, float | dict[str, float]]:
    """
    Calculates cai values for each codon

    :param handle: Handle to the file, or the filename as a string
    :param genetic_code_num: Genetic table number for codon table
    :param min_len_threshold: Minimum length of nucleotide sequence to be considered as gene
    :param gene_analysis: Option if gene analysis (True) or genome analysis (False) (optional)
    :param save_file: Option for saving the values in xlsx format (Optional)
    :param file_name: Intended file name (Optional)
    :param folder_path: Folder path where image should be saved (optional)
    :return: The dictionary containing codon and cai value pairs if gene_analysis is False, otherwise returns the
    dictionary containing gene name and corresponding codon and cai value pairs
    """
    try:
        _msg = "Starting CAI computation"
        logger.info(f"{_msg} as gene analysis") if gene_analysis else logger.info(
            f"{_msg} as genome analysis"
        )
        filterwarnings("ignore")
        cai_dict = {}
        records = parse(handle, "fasta")
        filtered_records = filter_reference(records, min_len_threshold, "nuc")
        if gene_analysis:
            for record in filtered_records:
                cai_val_dict = {}
                for codon in unambiguous_dna_by_id[genetic_code_num].forward_table:
                    cai_val = cai(
                        codon, references=[record.seq], genetic_code=genetic_code_num
                    )
                    cai_val_dict.update({codon: cai_val})
                cai_dict.update({record.description: cai_val_dict})
        else:
            for codon in unambiguous_dna_by_id[genetic_code_num].forward_table:
                cai_val = cai(
                    codon,
                    references=[record.seq for record in filtered_records],
                    genetic_code=genetic_code_num,
                )
                cai_dict.update({codon: cai_val})

        if save_file:
            name = file_name.with_suffix(".xlsx")
            make_dir(folder_path)
            file_path = folder_path / name
            if is_file_writeable(file_path):
                if gene_analysis:
                    df = pd.DataFrame.from_records(
                        [
                            (gene, codon, cai_val)
                            for gene, cai_vals in cai_dict.items()
                            for codon, cai_val in cai_vals.items()
                        ],
                        columns=["Gene", "Codon", "CAI_vals"],
                    )
                else:
                    df = pd.DataFrame(cai_dict.items(), columns=["Codon", "CAI_vals"])
                df.to_excel(file_path, float_format="%.4f", columns=df.columns)
                logger.info(
                    f"The CAI score file can be found at: {file_path.resolve()}"
                )

        return cai_dict
    except Exception as e:
        logger.error(e)
        sys.exit(1)
