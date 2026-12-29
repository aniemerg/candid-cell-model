"""PMID 16464467 reports stereociliary DOCK4-Ex49 localization,
harmonin binding, nucleotide-free Rac capture and Rac activation.
Select a hair-bundle isoform pulse distinct from general DOCK4.
Assume PDZ1 recruitment provides local substrate access with
permissive lipid background. No catalytic stimulation by USH1C
asserted. Leave the general PIP3-dependent pulse off here.

At fixed harmonin and RAC1 vary SANS and compare GTP consumption
and RAC1 effector capture. Count one DOCK4-Ex49 and one harmonin
in each assembled state. Only held contains nucleotide-free RAC1,
having discharged one GDP. Each completion loads one GTP.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_ankle_harmonin import free
from runs.contributions.l12_dock4 import Access, Dock4Switch, gtp, gdp, rac, inactive
from runs.contributions.l01_ska2 import SkaPairing
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Ex49Recruitment(SkaPairing):
    source = "Borrow harmonin tail-contact 1/(U T) capture and 2 T dwell."


enzyme, local, held = states = tuple(cell.stock(cytosol, name, U) for name in (
    "hair_cell_dock4_ex49", "ush1c_dock4_ex49", "ush1c_dock4_ex49_empty_rac1",
))
parts: tuple[Component, ...] = (
    Ex49Recruitment(first=free, second=enzyme, pair=local),
    Dock4Switch(enzyme=local, resting=inactive, bound=held, donor=gtp,
                released=gdp, active=rac).named("hair_bundle_rac_exchange"),
    Access(pool=enzyme).named("dock4_ex49_access"),
    synthesis(enzyme, 0 * U/T, source="Optional stereociliary Ex49 supply."),
    degradation(enzyme, 0.1/T, source="Borrow general DOCK4 10 T free lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
