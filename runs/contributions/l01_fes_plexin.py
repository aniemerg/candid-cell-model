"""R-HSA-399934. PMC125392, COS-7 PlexA1 phosphorylation and
rat brain Fes-CRMP complex. Select PLXNA1, retaining NRP1 and
SEMA3A through the pulse. Compare Rap1B reset and tubulin loading
as local active FES varies. Count both marked states in receptor,
phosphate and FES totals. Only occupied retains CRMP2.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l01_sema3a import site, free, atp_c, adp_c
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FesPlexin(Component):
    source = ("Assume rapid recruitment with one effective tyrosine mark "
              "per receptor unit and stable FES association afterward. "
              "Match nephrin FYN transfer at 1/T with unit inputs. "
              "Hold phosphatase return negligible during recruitment.")
    kinase: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=activity * kinase * receptor * donor,
                 per_cycle=[move(1, receptor, marked), spend(1, kinase), move(1, donor, spent)],
                 publish_extent=True)


class CrmpCapture(SkaPairing):
    source = ("Use marked complex as proxy for recruitment competence "
              "with CRAM permissive. Assume 1 T unit encounter and 2 T "
              "residence before resolving any CRMP tyrosine transfer.")


fes = cell.stock(cytosol, "plexin_accessible_active_fes", U)
marked = cell.stock(cytosol, "fes_liganded_phospho_plxna1", U)
occupied = cell.stock(cytosol, "fes_liganded_phospho_plxna1_crmp2", U)
parts: tuple[Component, ...] = (
    Access(pool=site).named("liganded_plxna1_access"),
    Access(pool=fes).named("active_fes_access"),
    FesPlexin(kinase=fes, receptor=site, marked=marked, donor=atp_c, spent=adp_c),
    CrmpCapture(first=marked, second=free, pair=occupied),
    synthesis(fes, 0 * U / T, source="Optional neuronal active FES pulse."),
    degradation(fes, 0.1 / T, source="Borrow free FYN 10 T lifetime."),
)
start: dict[Stock, Quantity] = {fes: 0 * U, marked: 0 * U, occupied: 0 * U}
