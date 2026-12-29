"""Partition POF1B between actin and keratin-linked desmosomes.

Q8WVV4, PMID 16773570 supports actin association. PMID 25084053
reports desmosomal and intermediate-filament localization in human
Caco-2 and HaCaT cells. Use a keratin-linked DSC2 plaque as a local
opportunity, without implying direct POF1B binding to DSC2. Assume
separate spatial pools and release before transfer or plaque breakup.

At fixed POF1B and ACTB filament vary assembled DSC2 plaques. Compare
ZO-1 linkage and keratin accessibility. Count one POF1B in each
complex. Only cortical retains one ACTB and only junctional retains
one DSC2 and its complete preexisting keratin footprint.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.destinations import filament
from runs.contributions.l01_dsc2 import attached
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EpithelialCapture(TransContact):
    source = (
        "Assume 1/(U T) encounter and 2 T residence at either location "
        "to isolate site availability during a short junction pulse."
    )


free, cortical, junctional = (cell.stock(cytosol, label, U) for label in (
    "free_pof1b", "pof1b_actb", "pof1b_dsc2_keratin",
))
parts: tuple[Component, ...] = (
    Access(pool=free).named("pof1b_access"),
    Access(pool=attached).named("dsc2_keratin_access"),
    EpithelialCapture(receptor=free, sites=filament, occupied=cortical).named("pof1b_cortex"),
    EpithelialCapture(receptor=free, sites=attached, occupied=junctional).named("pof1b_junction"),
)
start: dict[Stock, Quantity] = {free: 0 * U, cortical: 0 * U, junctional: 0 * U}
