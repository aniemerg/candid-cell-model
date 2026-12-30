"""UPB-P22087-Q9H8H0. Human NOL11 associates with fibrillarin in a
transcription-dependent processome (PMID 22916032). Resolve assembly
on a new 47S, without assuming direct binding. Compare matched free
NOL11 pulses after moving part of the available SSU sets into partial.
Follow MTR4 cleavage and competing H2A methylation. Each completed set
retains NOL11 and its FBL complement through recycling. Count one 47S
in the captured set, one FBL allotment in the committed U3 module.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_utpa import captured
from runs.contributions.l05_fbl import active
from runs.contributions.l07_sl1 import pre_rrna
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nop58 import nop58
from runs.nuclear_inventory import cell, nucleus
from runs import expression_sources
from runs.protein_turnover import degradation, synthesis


class Nol11Assembly(Component):
    source = (
        "PMID 34516797, human processome. Assume other U3 factors "
        "prepositioned, one limiting FBL allotment drawn from the "
        "competent nucleolar pool and one NOL11 per set. Use the "
        "l06_wdr75 encounter at 0.25 U and 1 T completion at unit "
        "47S and U3. Hepatocyte lifetimes lack conversion to T."
    )
    partial: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    guide: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    assembly = parameter(4 / (U * T), nonnegative=True)
    encounter = parameter(1 / (U * U * T), nonnegative=True)
    prime = cycle(rate=assembly * partial * factor,
                  per_cycle=[move(1, partial, primed), spend(1, factor)])
    capture = cycle(rate=encounter * primed * guide * precursor,
                    per_cycle=[move(1, primed, ready), spend(1, guide), spend(1, precursor)],
                    publish_extent=True)




class Nop56Guide(Component):
    source = (
        "O00567, PMID 12777385 and 34516797. Require one NOP56 and "
        "one limiting FBL per U3 assembly allotment. Assume remaining "
        "U3 partners supplied with NOP58-bound RNA. "
        "Binding includes maturation, with no binary contact implied. "
        "Assume 1 T loading at unit FBL and 4 T residence before "
        "release if not incorporated. Follow free FBL as NOP56 varies."
    )
    scaffold: Stock = reads_amount(U)
    # PMID 34516797, 12777385. Resolve one limiting NOP58 for
    # each U3 before NOP56 and FBL completion. Assume unmodified
    # NOP58 from l10_nop58 with the same basal encounter rate.
    # Compare U8 access at fixed NOP58 while varying nascent U3.
    precursor: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    engage = cycle(rate=loading * precursor * partner,
                   per_cycle=[move(1, precursor, core), spend(1, partner)])
    finish = parameter(1 / (U * U * T), nonnegative=True)
    load = cycle(rate=finish * scaffold * enzyme * core,
                 per_cycle=[move(1, core, particle), spend(1, scaffold), spend(1, enzyme)],
                 publish_extent=True)
    release = cycle(rate=off * particle,
                    per_cycle=[move(1, particle, core), form(1, enzyme), form(1, scaffold)])

precursor = cell.stock(nucleus, "u3_before_nop58_nop56_fbl", U)
core = cell.stock(nucleus, "u3_nop58_before_nop56_fbl", U)
nop56 = cell.stock(nucleus, "free_nop56", U)
u3 = cell.stock(nucleus, "nop56_fbl_u3_particle", U)
partial = cell.stock(nucleus, "ssu_sets_lacking_nol11_fbl", U)
primed = cell.stock(nucleus, "nol11_ssu_sets_lacking_fbl", U)
free = cell.stock(nucleus, "free_nol11", U)
# NOL11 (UniProt Q9H8H0, GO:0034455) supplies the nucleus pool read by Nol11Assembly.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The empty message cohort replaces the optional zero supply. The initial protein is
# unchanged.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_nol11 = measured_lifetime("NOL11", free)
expression_birth = expression_sources.supply(
    "NOL11", life_nol11.arrival, life_nol11.input(0 * U / T, 0.1 / T),
    source='Optional input for partial sets only.',
    route="nuclear", existing_message=True,
)
parts: tuple[Component, ...] = (
    Nop56Guide(scaffold=nop56, enzyme=active, particle=u3, precursor=precursor, partner=nop58, core=core),
    Access(pool=u3).named("nop56_u3_access"),
    Access(pool=nop56).named("nop56_access"),
    synthesis(nop56, 0 * U / T, source="Optional input for U3 assembly."),
    degradation(nop56, 0.1 / T, source="Borrow free FBL lifetime of 10 T."),
    Nol11Assembly(partial=partial, factor=free, primed=primed, guide=u3,
                  precursor=pre_rrna, ready=captured),
    Access(pool=free).named("nol11_access"),
    Access(pool=active).named("nucleolar_fbl_access"),
    *expression_birth.parts,
    life_nol11.retire(0.1 / T, source="Borrow the 10 T free FBL lifetime."),
)
start: dict[Stock, Quantity] = {partial: 0 * U, primed: 0 * U, free: 0 * U}
start.update({precursor: 0 * U, core: 0 * U, nop56: 0 * U, u3: 0 * U})
start.update(expression_birth.start)
parts = (*parts, *life_nol11.acquisition)
start.update(life_nol11.start)
