"""At fixed BMP9 compare ALK1 priming as a BMP3 pulse takes up
ActRIIB. Count one dimer and two receptor chains per occupied pair.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l12_mstn import two
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BmpThreeCapture(SkaPairing):
    source = (
        "P12645, PMID 22074949. Transfer the skeletal Acvr2b competition "
        "model to a human receptor cohort. Assume a mature dimer occupies "
        "one ActRIIB pair without ALK1 activation. Use activin E capture "
        "1/(U T) and escape 1/T. Omit BMP3-specific downstream signaling."
    )


ligand = cell.stock(cytosol, "external_bmp3_dimer", U)
held = cell.stock(cytosol, "bmp3_actriib", U)
parts: tuple[Component, ...] = (BmpThreeCapture(first=ligand, second=two, pair=held, off=1/T),)
start: dict[Stock, Quantity] = {ligand: 0 * U, held: 0 * U}
