"""A post-envelope-breakdown securin pulse in the mitotic cytosol.

R03 CPX-6087 Description, inferred assembly with unresolved multiplicities.
PMC2173548 connects human securin degradation to checkpoint satisfaction.
Use opposed KMN pairs as a graded proxy, without claiming all chromosomes
are attached. PMC4193920 Fig. 1A reports 4–5 times more free securin than
separase-associated securin in prometaphase-arrested HeLa cells. Borrow
4:1 for a normalized pulse and slower tagging of the associated fraction.
No separase output is inferred after the two tagged cohorts merge.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l09_turnover as p
from runs.contributions.l01_stag2 import paired
from runs.contributions.l09_uba6 import ubiquitin
from runs.contributions.l09_fem1a import donor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class MitoticTagging(Component):
    source = (
        "R-HSA-174121 PMID 12070128. At 0.5 U paired domains borrow "
        "cyclin capture 1/(U T) and escape 0.5/T. Assume half capture "
        "for separase-associated securin. One donor package per commitment "
        "at FEM1A unit transfer rate. Hold the original APC form "
        "until a proteasome accepts its tagged client."
    )
    ligase: Stock = reads_amount(U)
    opposed: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    capture = parameter(2 / (U * U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=capture * opposed * ligase * client,
                 per_cycle=[spend(1, ligase), spend(1, client), form(1, bound)])
    abort = cycle(rate=escape * bound,
                  per_cycle=[spend(1, bound), form(1, ligase), form(1, client)])
    commit = cycle(rate=transfer * bound * donor,
                   per_cycle=[spend(1, bound), spend(1, donor), form(1, tagged)],
                   publish_extent=True)


active = cell.stock(cytosol, "competent_apc_cdc20", U)
free = cell.stock(cytosol, "free_securin", U)
associated = cell.stock(cytosol, "separase_associated_securin", U)
tagged = cell.stock(cytosol, "tagged_securin", U)
occupied = cell.stock(cytosol, "proteasome_securin", U)
products = cell.stock(cytosol, "securin_peptide_equivalents", U)
# l09_cdc27 now supplies assembled APC/C via free CDC20.
loss = degradation(active, 0.1 / T, source="Assume 10 T lifetime before optional FZR1 exchange.")


class SecurinHandoff(Component):
    source = (
        "R-HSA-174202, PMID 12070128. Interpret each securin donor "
        "package as four Ub in a K11 chain. Return them at proteasome "
        "capture and count four per waiting client. Assume 1/(U T) "
        "handoff and rapid deubiquitination. Track SUMO APC4 and "
        "ordinary CDC20 complexes separately up to that point. "
        "Compare FZR1 exchange and UBA6 access under limited capacity."
    )
    waiting: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    busy: Stock = reads_amount(U)
    ub: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    deliver = cycle(rate=transfer * waiting * free,
                    per_cycle=[spend(1, waiting), spend(1, free), form(1, busy),
                               form(1, ligase), form(4, ub)], publish_extent=True)


def securin_capture(ligase, label):
    steps = []
    initial = {}
    waiting = tagged if ligase is active else cell.stock(cytosol, label + "_tagged_securin", U)
    if waiting is not tagged:
        initial[waiting] = 0 * U
    steps.append(SecurinHandoff(waiting=waiting, ligase=ligase, free=p.free, busy=occupied,
                                ub=ubiquitin).named(label + "_securin_handoff"))
    for name, client, scale in (("free", free, 2), ("associated", associated, 1)):
        key = label + "_" + name + "_securin"
        bound = cell.stock(cytosol, key, U)
        initial[bound] = 0 * U
        steps.append(p.Access(pool=bound).named(key + "_access"))
        steps.append(MitoticTagging(ligase=ligase, opposed=paired, donor=donor, client=client,
                                   bound=bound, tagged=waiting, capture=scale / (U * U * T)).named(key))
    return tuple(steps), initial


tagging, extra = securin_capture(active, "apc_cdc20")

processing = p.Process(bound=occupied, free=p.free, products=products).named("process_securin")
parts: tuple[Component, ...] = (loss, *tagging, processing)
# No opposed pairs initially. Tagging waits for the shared attachment model.
start: dict[Stock, Quantity] = {
    **extra, active: 1 * U, free: 0.8 * U, associated: 0.2 * U, tagged: 0 * U,
    occupied: 0 * U, products: 0 * U,
}
