"""Q16827 RHEA:10684. PMID 42957318 supports TrkB dephosphorylation
in mouse neurons. Transfer direction to a conditional human neuronal
pulse. Treat one effective phosphotyrosine as necessary for signaling,
without assigning the site. Consistent with l05_ntrk2, assume the
supplied receptor pairs already carry this mark. Binding and release
alone preserve it. Restrict access to undocked ligand-bound pairs.

Compare PLCG1 and S6K1 marking at matched BDNF and varied PTPRO.
Track one ligand dimer and one receptor pair even while silent.
Repriming returns the pair to the signaling cohort at one ATP cost.
Include starting marks in phosphate accounting. Water and H buffered.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_bdnf_s6 import occupied, ligand, atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TrkBReset(Component):
    source = "Borrow BDNF residence and unit kinase rate. Assume unit dephosphorylation rate at 1 U PTPRO."
    enzyme: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    silent: Stock = reads_amount(U)
    unprimed: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    priming = parameter(1 / (U * T), nonnegative=True)
    reset = cycle(rate=activity * enzyme * engaged,
                  per_cycle=[move(1, engaged, silent), form(1, pi)], publish_extent=True)
    release = cycle(rate=off * silent, per_cycle=[move(1, silent, unprimed), form(1, ligand)])
    capture = cycle(rate=binding * ligand * unprimed,
                    per_cycle=[move(1, unprimed, silent), spend(1, ligand)])
    restore = cycle(rate=priming * silent * atp,
                    per_cycle=[move(1, silent, engaged), move(1, atp, adp)], publish_extent=True)


enzyme, silent, free = (
    cell.stock(cytosol, name, U) for name in ("surface_active_ptpro", "bdnf_unprimed_trkb", "unprimed_trkb_pairs")
)
parts: tuple[Component, ...] = (
    TrkBReset(enzyme=enzyme, engaged=occupied, silent=silent, unprimed=free,
              ligand=ligand, atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=ligand).named("external_bdnf_access"),
    Access(pool=silent).named("unprimed_bdnf_trkb_access"),
    synthesis(enzyme, 0 * U / T, source="Optional neuronal surface PTPRO."),
    degradation(enzyme, 0.1 / T, source="Assume five ligand dwell times."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (enzyme, silent, free)}
