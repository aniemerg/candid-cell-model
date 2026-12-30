"""Score the last two suspended-volume histograms without refitting."""
import json

from .wet_release import compare_all,frozen
from .wet_revision import PRED
from .wet_mass import SOURCE
from .measures import OUT,digest


def transfer(output=OUT):
    cfg=json.loads((PRED/"settings.json").read_text())
    if digest(SOURCE/"coulter_2024_repeats_1_6.csv.gz")!=cfg["training_sha256"]:
        raise ValueError("Development data changed")
    compare_all("transfer",dict((*frozen(),*frozen(PRED))),output/"wet_transfer")


if __name__=="__main__":
    transfer()
