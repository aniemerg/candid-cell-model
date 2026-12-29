"""Replace an equal portion of active NSF with phospho-NSF.

Compare dense-core SNARE reuse and shared ATP at equal starting
hexamers with varied PTPN9. Count one representative phosphotyrosine
per inhibited hexamer and one liberated Pi per hydrolytic event.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_cog import nsf
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NsfRecovery(Component):
    source = (
        "P43378 RHEA:10684. PMID 15322554 PTP-MEG2 dephosphorylation "
        "of NSF. Tyr83 phosphorylation prevented alphaSNAP binding "
        "while increasing ATPase activity. Assume one marked subunit "
        "blocks productive disassembly, with residual ATP consumption "
        "of one ATP/T at unit ATP. Basal hydrolysis of unmarked NSF "
        "omitted. Assume 1 T recovery at unit vesicle-local enzyme, "
        "rapid mixing after recovery, buffered water and no remarking."
    )
    enzyme: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    recovered: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    uncoupled = parameter(1 / (U * T), nonnegative=True)
    remove = cycle(rate=activity * enzyme * marked,
                   per_cycle=[move(1, marked, recovered), form(1, pi)], publish_extent=True)
    hydrolyze = cycle(rate=uncoupled * marked * atp,
                      per_cycle=[move(1, atp, adp), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "vesicle_active_ptpn9", U)
marked = cell.stock(cytosol, "nsf_hexamer_py83", U)
route = NsfRecovery(enzyme=active, marked=marked, recovered=nsf, atp=atp_c, adp=adp_c, pi=phosphate_c)
supply = synthesis(active, 0.1 * U / T, source="Assume balanced recruitment at unit enzyme.")
loss = degradation(active, 0.1 / T, source="Borrow PTPN1 mean lifetime of 10 T.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, marked: 0 * U}
