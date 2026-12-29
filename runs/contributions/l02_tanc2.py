"""PMID 21068316 and PMC6077247. Test a neuronal pulse where
PSD-95 recruits TANC2 to a patch that can retain an arriving
KIF1A dense-core carrier. Assume liprin and Ca-calmodulin are
permissive. No assertion that all KIF1A cargo requires DLG4.
Use a shared motor supply before dendritic vs axonal selection.
Track DCV retention only, distinct from VAMP2 precursors.

At matched DCV and VAMP2 input vary TANC2. Compare terminal
VAMP2 delivery and mobile DLG4 for NR2B. Count one motor team in
each moving or captured state and one DLG4:TANC2 in both empty
and occupied patches. One effective ATP per transit. Assume
rapid motor release into the reusable pool on cargo deposition.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l08_dlg4 import dlg4
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_kif1a import motor, polymer, atp_c, adp_c, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DendriticCarrier(Component):
    source = "Borrow KIF1A unit capture and 1 U track half-scale. Assume 1 T local deposition."
    team: Stock = reads_amount(U)
    vesicle: Stock = reads_amount(U)
    moving: Stock = reads_amount(U)
    tracks: Stock = reads_amount(U)
    patch: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    deposited: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    load = parameter(1 / (U*T), nonnegative=True)
    travel = parameter(1 / (U*U*T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=load * team * vesicle, per_cycle=[move(1, vesicle, moving), spend(1, team)])
    arrive = cycle(rate=travel * moving * atp * patch * tracks / (tracks + 1 * U),
                   per_cycle=[move(1, moving, held), spend(1, patch), move(1, atp, adp), form(1, pi)])
    deposit = cycle(rate=release * held,
                    per_cycle=[move(1, held, deposited), form(1, patch), form(1, team)], publish_extent=True)


free, patch, vesicle, moving, held, deposited = states = tuple(cell.stock(cytosol, name, U) for name in (
    "dendritic_tanc2", "dlg4_tanc2", "mobile_dendritic_dcv", "kif1a_dendritic_dcv",
    "dlg4_tanc2_kif1a_dcv", "postsynaptic_retained_dcv",
))
parts: tuple[Component, ...] = (
    SkaPairing(first=dlg4, second=free, pair=patch, off=0.25/T).named("dlg4_tanc2_contact"),
    DendriticCarrier(team=motor, vesicle=vesicle, moving=moving, tracks=polymer, patch=patch,
                     held=held, deposited=deposited, atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=patch).named("dlg4_tanc2_access"),
    Access(pool=free).named("tanc2_access"),
    # The DLG4:TANC2 patch here and liprin-alpha2 (l01b_ppfia2_kif1a) both capture moving carriers.
    Access(pool=moving).named("kif1a_dendritic_dcv_access"),
    synthesis(free, 0 * U/T, source="Optional dendritic TANC2 input."),
    degradation(free, 0.05/T, source="Assume free lifetime five DLG4 contact times."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
