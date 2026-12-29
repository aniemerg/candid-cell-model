"""UPB-P10071-Q86YF9. DZIP1 keeps full-length GLI3 in the cytoplasm.

PMID 23955340 (Wang et al. 2013, J Biol Chem 288:29518; mouse cells).
DZIP1 binds GLI3 and limits its nuclear entry, and separately supports
ciliogenesis. The ciliogenesis side is carried by l01_dzip1_ift88.
Add the retention: available basal-body DZIP1 holds mobile cytosolic
full-length GLI3 before SUFU capture and ciliary transit in l12_gli3_ift.

Held GLI3 cannot reach the cilium, so nuclear phospho-GLI3 and GLI1
promoter occupancy in l01_gli3 fall for the same GLI3 input. Held DZIP1
is unavailable for the PCM1 coat in l01_dzip1, IFT88 capture and GDI2
displacement. Compare nuclear phospho-GLI3 and early IFT-B launch as
DZIP1 varies at matched GLI3, SUFU and SMO. The repressor form and the
net sign of Hedgehog output in a tissue are not inferred.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_dzip1 import adaptor
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l12_gli3_ift import mobile
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CytoplasmicRetention(SkaPairing):
    source = (
        "PMID 23955340, qualitative. No affinity or rate measured. "
        "Assumed on the illustrative U, T scale: one DZIP1 per GLI3, "
        "with the 1/(U T) capture and 2 T residence that l12_gli3_ift "
        "uses for SUFU, so neither retention is favored. Held GLI3 is "
        "assumed sheltered from the 0.1/T mobile loss in l01_gli3_loss, "
        "as SUFU-bound GLI3 is there."
    )


held = cell.stock(cytosol, "dzip1_gli3", U)
parts: tuple[Component, ...] = (
    CytoplasmicRetention(first=adaptor, second=mobile, pair=held).named("l12_gli3_dzip1_retention"),
)
# Held counts one DZIP1 and one full-length GLI3. Both free pools are
# declared, started and shared by their owners.
start: dict[Stock, Quantity] = {held: 0 * U}
