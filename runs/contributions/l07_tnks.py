"""An optional cytosolic tankyrase route competes for mobile Axin.

O95271 PMID 19759537 links TNKS and Axin turnover. PMID 21478859
supports PAR-directed RNF146 recognition and ubiquitylation. Use two
ADP-ribose units as the shortest model polymer with an internal linkage,
not a measured recognition threshold. Assume committed Axin leaves the
LRP6-accessible pool on first modification. No reverse editing during
this pulse. Keep ADP-ribose equivalents with the cargo through disposal.

Compare 0 and 0.25 U active TNKS at equal RNF146 and WNT inputs.
Follow LRP6 capture and proteasome occupancy. Include all intermediate
and retired units in Axin accounting. One ADP-ribose in mono and two
in each downstream state count the NAD spent and nicotinamide returned.
Ubiquitin donor packages follow the existing cytosolic ligase budget.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs import protein_turnover as pt
from runs.contributions.l06_cdk14 import axin
from runs.contributions.l06_ldh4 import nad
from runs.contributions.l06_nnmt import nicotinamide
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_spop import Tagging
from runs.contributions.l09_turnover import Access, free, Process
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AxinRibosylation(Component):
    source = (
        "O95271. Assume equal dilute initiation and extension rates "
        "of 0.5/T at 1 U enzyme and NAD, borrowing SIRT1 donor scale. "
        "Protons implicit. One active TNKS unit per catalytic site."
    )
    enzyme: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    initiate = cycle(
        rate=activity * enzyme * mobile * substrate,
        per_cycle=[move(1, mobile, first), move(1, substrate, product)], publish_extent=True,
    )
    extend = cycle(
        rate=activity * enzyme * first * substrate,
        per_cycle=[move(1, first, polymer), move(1, substrate, product)], publish_extent=True,
    )


class AxinCommitment(Tagging):
    source = "PMID 21478859. Assume one E2 package per PAR client on shared cytosolic timing."


tnks = cell.stock(cytosol, "active_tnks", U)
ligase = cell.stock(cytosol, "active_rnf146", U)
mono = cell.stock(cytosol, "axin_mono_adpr", U)
poly = cell.stock(cytosol, "axin_di_adpr", U)
tagged = cell.stock(cytosol, "tagged_axin_di_adpr", U)
occupied = cell.stock(cytosol, "proteasome_axin_di_adpr", U)
retired = cell.stock(cytosol, "retired_axin_di_adpr", U)
start: dict[Stock, Quantity] = {stock: 0 * U for stock in (tnks, ligase, mono, poly, tagged, occupied, retired)}
writer = AxinRibosylation(
    enzyme=tnks, mobile=axin, first=mono, polymer=poly, substrate=nad, product=nicotinamide,
)
parts: tuple[Component, ...] = (
    writer, AxinCommitment(ligase=ligase, donor=donor, client=poly, tagged=tagged),
    Delivery(extracted=tagged, available=free, occupied=occupied).named("deliver_axin"),
    # l09_usp34_par_axin strips the RNF146 tag beside proteasome delivery. One policy, here.
    Access(pool=tagged).named("tagged_axin_di_adpr_access"),
    Process(bound=occupied, free=free, products=retired).named("process_axin"),
    *(process for stock in (tnks, ligase) for process in (
        pt.synthesis(stock, 0 * U / T, source="Optional active cytosolic cohort."),
        pt.degradation(stock, 0.1 / T, source="Borrow cytosolic ligase lifetime of 10 T."),
    )),
)
