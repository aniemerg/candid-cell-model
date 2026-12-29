"""Q9H0H3 Q13541, PMID 22578813. KLHL25-CUL3 targets
hypophosphorylated 4E-BP1 when eIF4E is unavailable. Resolve only
the unprimed free subset. Bound MAP1B inhibitor is protected. Do
not infer susceptibility of the Thr37/46 pair or released forms.

At fixed unprimed input compare MAP1B cap occupancy and eIF4G
access across KLHL25 pulses. Count tagged, occupied and processed
protein in the 4E-BP1 balance. One paired CUL3-RBX1 set is committed
per functional adaptor set and retires intact as in SPOP. Borrow
its effective unit encounter rates and one charged donor package
per tagged client. Omit ubiquitin recovery.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l09_spop as c, l09_turnover as p
from runs.contributions.l06_bp1_priming import free
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


adaptor, active, tagged, occupied, products = (cell.stock(cytosol, name, U) for name in (
    "available_klhl25_sets", "active_klhl25_cul3", "tagged_eif4ebp1",
    "proteasome_eif4ebp1", "eif4ebp1_peptide_equivalents",
))
parts: tuple[Component, ...] = (
    c.Assembly(core=c.core_c, adaptor=adaptor, active=active).named("assemble_klhl25"),
    c.Tagging(ligase=active, donor=donor, client=free, tagged=tagged).named("tag_eif4ebp1"),
    Delivery(extracted=tagged, available=p.free, occupied=occupied).named("deliver_eif4ebp1"),
    p.Process(bound=occupied, free=p.free, products=products).named("process_eif4ebp1"),
    p.Access(pool=adaptor).named("klhl25_access"),
    p.Access(pool=free).named("unprimed_eif4ebp1_access"),
    synthesis(adaptor, 0 * U / T, source="Optional cytosolic KLHL25 supply."),
    degradation(adaptor, 0.1 / T, source="Illustrative 10 T free lifetime."),
    degradation(active, 0.1 / T, source="Assume matching whole ligase turnover."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (adaptor, active, tagged, occupied, products)}
