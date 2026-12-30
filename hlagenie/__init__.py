from .configs import config  # for configurations

__author__ = "Giovanni Biagini"
__version__ = "0.5.0"


def init(
    imgt_version: str = "Latest",
    data_dir: str = None,
    load_mac: bool = True,
    cache_size: int = config["DEFAULT_CACHE_SIZE"],
    ungap: bool = True,
    imputed: bool = False,
    imputation_method: str = "segment_knn",
):
    from .genie import GENIE

    genie = GENIE(
        imgt_version=imgt_version,
        data_dir=data_dir,
        load_mac=load_mac,
        cache_size=cache_size,
        ungap=ungap,
        imputed=imputed,
        imputation_method=imputation_method,
    )

    return genie
