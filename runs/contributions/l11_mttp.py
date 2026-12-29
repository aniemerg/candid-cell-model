"""Generate lipid allotments for intestinal ApoB48 and SAR1B export.

Pulse ER PC and TAG without preloaded allotments. Compare secreted
particles and competing Rab18 droplet delivery. Each new allotment
tracks one PC and one TAG tracer, retained through particle export.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_pitpna import er_pc
from runs.contributions.l04_apob import lipid
from runs.contributions.l12_tmem68 import tag
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class LipidProvision(Component):
    source = (
        "P55157 RHEA:38571, PMID 22121032 mouse liver comparison of "
        "phospholipid and neutral lipid transfer by MTP orthologs. "
        "Assume transfer to an ER luminal cohort in enterocytes by "
        "mature MTTP-P4HB. Track PC then TAG as representative tracers "
        "per allotment, not a full particle composition. Assume rapid "
        "leaflet access, 1/T transfers at unit inputs as for ApoB48 "
        "assembly and shared TAG access of 2/T. Final fusion implicit."
    )
    enzyme: Stock = reads_amount(U)
    pc: Stock = reads_amount(U)
    luminal: Stock = reads_amount(U)
    neutral: Stock = reads_amount(U)
    allotment: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    loading = parameter(1 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(neutral, capacity=ceiling * neutral, grant=proportional)
    prime = cycle(rate=transfer * enzyme * pc, per_cycle=[move(1, pc, luminal)], publish_extent=True)
    fill = cycle(rate=loading * enzyme * luminal * neutral,
                 per_cycle=[move(1, luminal, allotment), spend(1, neutral)], publish_extent=True)


enzyme = cell.stock(cytosol, "er_active_mttp_p4hb", U)
luminal = cell.stock(cytosol, "er_luminal_particle_pc", U)
parts: tuple[Component, ...] = (
    LipidProvision(enzyme=enzyme, pc=er_pc, luminal=luminal, neutral=tag, allotment=lipid),
    synthesis(enzyme, 0 * U / T, source="Optional intestinal MTP pulse."),
    degradation(enzyme, 0.1 / T, source="Assume 10 T lifetime like the editing complex."),
)
start: dict[Stock, Quantity] = {enzyme: 0 * U, luminal: 0 * U}
