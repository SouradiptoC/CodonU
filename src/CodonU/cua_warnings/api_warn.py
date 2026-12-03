from .codon_usage_warns import CodonUsageWarning


class ApiWarning(CodonUsageWarning):
    """
    Occurs when no API key is provided
    """

    def __init__(self):
        self.msg = 'No API key provided. Providing NCBI API key will increase the speed'
        super().__init__(self.msg)
