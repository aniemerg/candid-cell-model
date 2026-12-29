"""Commit a supplied cohort of qualifying host messages to decay.

CPX-2827 Description and 1:1:1 roster. Mammalian SMG1C interaction
analysis (PMID 25002321) motivates separating UPF1 docking from kinase
action. Assume UPF2 and terminating complexes present on the supplied
cohort. Neither ordinary ACTB nor ALDH2 is designated a decay target.
Use one representative phosphorylation per message, ignoring extra
phosphosites and helicase work. Return UPF1 after recognition by the
downstream decay machinery, lumping dephosphorylation into release.

All rates assumed. Use unit encounter scales, a 1 T mean handoff delay
and 10 T free enzyme lifetime. Closed UPF1 supply over the short run.
Only added messages can incur a debit against shared cytosolic ATP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l10_exchange as energy
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Surveillance(Component):
    source = "CPX-2827. Count messages in encounter, phosphorylated and committed states."
    kinase: Stock = reads_amount(U)
    reader: Stock = reads_amount(U)
    qualifying: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    committed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    turnover = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(kinase, capacity=ceiling * kinase, grant=proportional)
    recruit = cycle(
        rate=association * kinase * reader * qualifying,
        per_cycle=[spend(1, kinase), spend(1, reader), spend(1, qualifying), form(1, docked)],
    )
    phosphorylate = cycle(
        rate=turnover * docked * atp,
        per_cycle=[spend(1, docked), spend(1, atp), form(1, adp), form(1, kinase), form(1, marked)],
        publish_extent=True,
    )
    commit = cycle(
        rate=release * marked,
        per_cycle=[spend(1, marked), form(1, reader), form(1, committed)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_smg1c", U)
upf1 = cell.stock(cytosol, "available_upf1", U)
qualifying = cell.stock(cytosol, "nmd_qualifying_host_rna", U)
docked = cell.stock(cytosol, "smg1c_upf1_rna", U)
marked = cell.stock(cytosol, "phospho_upf1_rna", U)
committed = cell.stock(cytosol, "nmd_committed_rna", U)
surveillance = Surveillance(
    kinase=active, reader=upf1, qualifying=qualifying, docked=docked, marked=marked,
    committed=committed, atp=energy.atp_c, adp=energy.adp_c,
)
parts: tuple[Component, ...] = (
    surveillance,
    synthesis(active, 0.05 * U / T, source="Effective SMG1C assembly and activation."),
    degradation(active, 0.1 / T, source="Assume turnover of unbound SMG1C."),
)
start: dict[Stock, Quantity] = {
    active: 0.5 * U, upf1: 0.5 * U, qualifying: 0 * U, docked: 0 * U, marked: 0 * U, committed: 0 * U,
}
