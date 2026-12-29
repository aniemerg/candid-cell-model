"""MK2 acts on the RNA-bound form of cytosolic ZFP36L1.

R-HSA-450474 explicitly accounts for three ATP and the Ser54/92/203
product. Ignore an unresolved fourth site. Track active phospho-MK2
(S272, T222, T334). PMID 18326031 finds preserved binding and recruitment
despite slower decay. Reuse the unmodified exchange rates. Assume the
inhibition occurs at productive DCP2 action, with a provisional fourfold
slowdown. This is a branch-level delay, not a measured enzyme effect.
No dephosphorylation during the short pulse. Free phosphoprotein can
bind another message. Count phosphate on all three modified states.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l04_brf1_binding as binding, l04_brf1_decay as basal
from runs.contributions import l04_dcp2 as decay, l04_pnrc2 as adaptor, l10_exchange as energy
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MK2Response(Component):
    source = "R-HSA-450474. Lump sequential transfers at 1/T at unit kinase and ATP."
    active: Stock = reads_amount(U)
    incoming: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    modify = cycle(
        rate=activity * active * incoming * atp,
        per_cycle=[spend(1, incoming), spend(3, atp), form(1, bound), form(3, adp)],
        publish_extent=True,
    )


class ModifiedHandoff(Component):
    source = "PMID 18326031. Share DCP1A with existing adaptors and preserve its release."
    bound: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    body: Stock = reads_amount(U)
    cap: Stock = reads_amount(U)
    relative = parameter(0.25, within=(0, 1))
    recruit = cycle(
        rate=basal.handoff.binding * bound * adaptor,
        per_cycle=[spend(1, bound), spend(1, adaptor), form(1, docked)],
    )
    process = cycle(
        rate=relative * decay.decapping.activity * enzyme * docked,
        per_cycle=[spend(1, docked), form(1, factor), form(1, adaptor),
                   form(1, body), form(1, cap)], publish_extent=True,
    )


active = cell.stock(cytosol, "phospho_active_mk2", U)
free = cell.stock(cytosol, "triphospho_zfp36l1", U)
bound = cell.stock(cytosol, "triphospho_zfp36l1_message", U)
docked = cell.stock(cytosol, "triphospho_zfp36l1_dcp1a_message", U)
parts: tuple[Component, ...] = (
    MK2Response(active=active, incoming=basal.bound, bound=bound, atp=energy.atp_c, adp=energy.adp_c),
    binding.AREBinding(cap=binding.message, partner=free, occupied=bound).named("phospho_brf1_binding"),
    binding.cap.CapAccess(cap=binding.message).named("fos_template_access"),
    binding.cap.CapAccess(cap=bound).named("phospho_brf1_access"),
    ModifiedHandoff(bound=bound, factor=free, adaptor=adaptor.dcp1a, docked=docked,
                    enzyme=decay.dcp2, body=decay.are_body, cap=decay.cap),
    synthesis(active, 0 * U / T, source="No sustained MK2 activation in the reference pulse."),
    degradation(active, 0.1 / T, source="Assume 10 T active kinase lifetime."),
)
# Optional activated kinase cohort. No default stress signal.
start: dict[Stock, Quantity] = {active: 0 * U, free: 0 * U, bound: 0 * U, docked: 0 * U}
