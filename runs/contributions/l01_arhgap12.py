"""ARHGAP12 links monomer availability to RAC1 reset.

Q8IWW6, PMID 26465210. PMC6960015 Fig 2 reports an apparent
1:1 complex with a truncated protein and stabilized monomer in
vitro. Transfer to cytosolic ACTB and full-length ARHGAP12 in a
conditional cortical pulse. Select RAC1 only. Assume complete
inhibition while bound and no effector-bound RAC1 hydrolysis.

At fixed total GAP vary PFN2. Compare Rac-dependent WAVE2 assembly
and Arp2/3 recruitment. Each inhibited complex holds one soluble
ACTB and one GAP, with no polymer debit. Hydrolysis retains the
same RAC1 and GDP and releases one phosphate.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_arhgap25 import RacGap, rac, inactive, phosphate_c
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import actb_protein, cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RpelBinding(TransContact):
    source = "Assume 1/(U T) capture and 2 T residence, with nucleotide state buffered."


class RpelGap(RacGap):
    source = "Borrow ARHGAP25 1/(U T) activity per free enzyme. Buffer water."


free = cell.stock(cytosol, "available_arhgap12", U)
held = cell.stock(cytosol, "arhgap12_rpel_actb", U)
parts: tuple[Component, ...] = (
    RpelBinding(receptor=free, sites=actb_protein, occupied=held),
    RpelGap(enzyme=free, on=rac, off=inactive, pi=phosphate_c),
    Access(pool=free).named("arhgap12_contact_access"),
    synthesis(free, 0 * U / T, source="Optional mature GAP input."),
    degradation(free, 0.1 / T, source="Borrow free ARHGAP25 lifetime 10 T."),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
