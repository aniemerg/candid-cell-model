"""Q8N5V2. NGEF (ephexin-1) docks on engaged EphA4, is marked and loads RhoA.

R-HSA-3928602 NGEF binds EPHA, R-HSA-3928648 SFKs phosphorylate NGEF
and R-HSA-3928651 NGEF exchanges GTP for GDP on RHOA. GO:0005085,
PMID 15848799 (ephexin1-knockout mouse neurons): EphA signaling
tyrosine-phosphorylates ephexin1, which raises exchange on RhoA and
leaves Rac1 and Cdc42 exchange unchanged. PMID 11336673 (primary
neurons): ephrin-A stimulation acts through ephexin to activate RhoA.
The marked residue is Tyr87 in the paper's construct, recalled from
its full text and not stated in the abstract.

No Eph receptor was present. Supply an ephrin-A engaged, kinase
competent EphA4 cohort as a conditional neuronal input, with no
ligand or clustering modeled. Clathrin uptake of the same engaged
cohort now lives in l11b_eph_efn_uptake and competes with docking
for it through the allocation policy added below. The recruited partner is
NGEF. Once marked it holds membrane RhoA-GDP from the l05_ggtase pool
that the generic GEF and Ephexin5 also use, and returns RhoA-GTP to
the l02_arhgap18 signal read by DIAPH1 growth and GAP reset. Compare
those at fixed RhoA across engaged receptor and NGEF supply.

Count one receptor and one NGEF in docked, marked and empty, one
phosphate in marked and empty, one RhoA in empty. Limiting case:
unmarked NGEF does no exchange here, so its basal activity on RhoA,
Rac1 and Cdc42 is left out. Implemented without execution,
illustrative U,T scale.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_arhgap18 import gdp, gtp, membrane, signal
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_arhgef15 import EphexinExchange
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EphexinDocking(Component):
    source = (
        "Assumed: 1 T capture at unit engaged receptor and 2 T "
        "residence, as for other docking steps in the cell. The "
        "Src-family kinase that p-EPHA recruits (R-HSA-3928584) is "
        "absorbed into the engaged receptor, one competent kinase "
        "per docked NGEF, so marking is 1/(U T) in docked and ATP "
        "with one ATP per mark. Removal at 0.25/T absorbs an "
        "unidentified tyrosine phosphatase at fixed abundance and "
        "releases one Pi. A marked NGEF stays on its receptor. No "
        "measured rate is transferred."
    )
    gef: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    marking = parameter(1 / (U * T), nonnegative=True)
    clearing = parameter(0.25 / T, nonnegative=True)
    dock = cycle(rate=capture * gef * receptor,
                 per_cycle=[spend(1, gef), spend(1, receptor), form(1, docked)])
    undock = cycle(rate=off * docked,
                   per_cycle=[spend(1, docked), form(1, gef), form(1, receptor)])
    mark = cycle(rate=marking * docked * atp,
                 per_cycle=[move(1, docked, marked), move(1, atp, adp)], publish_extent=True)
    unmark = cycle(rate=clearing * marked, per_cycle=[move(1, marked, docked), form(1, pi)])


class EphexinOneExchange(EphexinExchange):
    source = (
        "PMID 15848799 phosphorylation raises ephexin1 exchange on "
        "RhoA. Borrow the l12_arhgef15 Ephexin5 scheme and rates: one "
        "factor held per empty RhoA, 1 T capture at unit partner, "
        "0.5 T loading at 1 U nucleotide, equal GDP and GTP "
        "association. No GTP cleavage here."
    )


free, receptor, docked, marked, empty = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "available_ngef", "ephrin_engaged_epha4", "epha4_ngef", "epha4_ngef_py",
        "epha4_ngef_py_empty_rhoa"))
parts: tuple[Component, ...] = (
    EphexinDocking(gef=free, receptor=receptor, docked=docked, marked=marked,
                   atp=atp_c, adp=adp_c, pi=phosphate_c).named("l08b_ngef_docking"),
    EphexinOneExchange(enzyme=marked, resting=membrane, empty=empty, active=signal,
                       donor=gtp, released=gdp).named("l08b_ngef_rhoa_exchange"),
    # Unmarking and RhoA capture draw on marked, docking and loss on free.
    Access(pool=marked).named("l08b_ngef_marked_access"),
    Access(pool=free).named("l08b_ngef_free_access"),
    # Ephexin docking is no longer the only use of the engaged receptor:
    # l11b_eph_efn_uptake loads the same cohort into a clathrin pit. The
    # owner carries the one allocation policy for that contest.
    Access(pool=receptor).named("l08b_ngef_receptor_access"),
    synthesis(free, 0 * U / T, source="Optional neuronal NGEF supply, no message modeled."),
    degradation(free, 0.05 / T, source="Borrow the Ephexin5 free lifetime of 20 T."),
)
# Empty by default. Needs supplied NGEF and engaged EphA4 together.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
