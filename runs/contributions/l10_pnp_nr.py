"""MAR08791 and MAR04262. Compare direct NR phosphorylation with
PNP cleavage at equal NR input. Cytosolic NAMPT can recapture the
base for NMNAT2 or lose it to NNMT. Salvage replaces the original
ribose with one from shared PRPP, leaving ribose-1-P for PGM2.
Count one nicotinamide each in NR, free base, methylated base, NMN
and NAD species. Nuclear NAMPT stays a separate cohort.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_pnp import active as pnp, ribose
from runs.contributions.l03_nqo2 import nr
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l06_nnmt import nicotinamide
from runs.contributions.l06_nudt12 import released
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_nampt import prpp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RibosidePartition(Component):
    source = (
        "PMID 36265580 mammalian cellular PNP-dependent NR cleavage. "
        "Borrow l01_pnp dilute forward rate at low purine occupancy, "
        "buffer protons. P43490 PMC2657875 Fig 8B, ATP-assisted human "
        "NAMPT. Borrow l12_nampt 1 ATP hydrolysis per NMN and 0.5/T "
        "turnover at unit inputs. Assume fast nuclear PRPP exchange."
    )
    phosphorylase: Stock = reads_amount(U)
    transferase: Stock = reads_amount(U)
    nucleoside: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    nmn: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    cleavage = parameter(1 / (U * U * T), nonnegative=True)
    recovery = parameter(0.5 / (U * U * U * T), nonnegative=True)
    split = cycle(rate=cleavage * phosphorylase * nucleoside * phosphate,
                  per_cycle=[move(1, nucleoside, base), move(1, phosphate, sugar)], publish_extent=True)
    salvage = cycle(rate=recovery * transferase * base * activated * atp,
                    per_cycle=[move(1, base, nmn), spend(1, activated), form(1, ppi),
                               move(1, atp, adp), form(1, phosphate)], publish_extent=True)


nampt = cell.stock(cytosol, "active_nampt", U)
parts: tuple[Component, ...] = (
    RibosidePartition(phosphorylase=pnp, transferase=nampt, nucleoside=nr,
                      phosphate=phosphate_c, base=nicotinamide, sugar=ribose, activated=prpp,
                      nmn=released, atp=atp_c, adp=adp_c, ppi=ppi),
    Access(pool=nicotinamide).named("cytosolic_nicotinamide_access"),
    synthesis(nampt, 0.01 * U / T, source="Assume 0.1 U resting sites as for NMNAT2."),
    degradation(nampt, 0.1 / T, source="Borrow 10 T nuclear NAMPT lifetime."),
)
start: dict[Stock, Quantity] = {nampt: 0.1 * U}
