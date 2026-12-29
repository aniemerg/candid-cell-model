"""RHEA:67588 and PMC7337524 Fig 4 support FAD-cap cleavage.
Cell evidence concerns short RNA. Follow only supplied accessible
cytosolic FAD-capped mRNA, without inferring basal abundance or
a particular transcript. Buffer water, protons and permissive metals.

At matched NAD-capped RNA vary FAD-capped input and follow NMN
release and FMN recovery. Each bound RNA retains one NUDT16 and
one FMN equivalent. After cleavage its AMP stays on the RNA.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l04_nudt16_vapa as cap, l08_riboflavin as vitamin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FadRemoval(cap.NudtCap):
    source = "Borrow 1 T capture at 1 U enzyme and 1 T turnover from the NAD pulse."


capped, held, body = (
    cell.stock(cytosol, name, U)
    for name in ("fad_capped_mrna", "nudt16_fad_mrna", "fad_derived_monophosphate_mrna")
)
parts: tuple[Component, ...] = (
    FadRemoval(enzyme=cap.hydrolase.active, target=capped, held=held, body=body, cap=vitamin.fmn),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (capped, held, body)}
