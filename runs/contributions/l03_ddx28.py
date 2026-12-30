"""Q9NUL7 RHEA:13065, PMIDs 25683708 and 34315873. Human late
pre-39S state 1 shows DDX28 contacting domain V and immature structural
mt-tRNA Val. Test capture from the soluble uncharged VARS2 pool by a
16S scaffold, then ATP-dependent release before MTERF4 engagement.
This is a conditional ordering and excludes the alternative Phe route
from these particles. Retain all other structural subunits implicitly.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l03_pusl1 import scaffold
from runs.contributions.l03_vars2 import free
from runs.contributions.l06_mterf4 import immature
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_m, adp_m
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ValineParticle(Component):
    source = (
        "Lump capture with DDX28 binding. Assume unit encounter times "
        "at unit stocks as for PUSL1 and one ATP per successful release. "
        "Buffer Mg, protons and water. Bound helicase protected."
    )
    enzyme: Stock = reads_amount(U)
    trna: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=k * enzyme * trna * particle,
                 per_cycle=[spend(1, enzyme), spend(1, trna), move(1, particle, complexed)],
                 publish_extent=True)
    remodel = cycle(rate=release * complexed * atp,
                    per_cycle=[move(1, complexed, ready), form(1, enzyme),
                               move(1, atp, adp), form(1, pi)], publish_extent=True)


active = cell.stock(matrix, "active_ddx28", U)
bound = cell.stock(matrix, "ddx28_val_pre39s", U)
# Niu PMID 35579278 EV2 Tab3 row 9461 median 15000 copies per
# primary hepatocyte (n=3). Nuclear fraction, ploidy, activity and
# scale unresolved. Mathieson PMID 29449567 Data 2 row 1177 mean
# 20.329 and 17.162 h, nondividing hepatocytes, local 10 min/T.
loss = 0.693147 / (18.7455 * 6 * T)
parts: tuple[Component, ...] = (
    ValineParticle(enzyme=active, trna=free, particle=scaffold, complexed=bound,
                   ready=immature, atp=atp_m, adp=adp_m, pi=phosphate),
    Access(pool=free).named("mt_val_rna_access"),
    Access(pool=active).named("ddx28_access"),
    synthesis(active, loss * (1 * U), source="Assume unit free matrix cohort."),
    degradation(active, loss, source="Free helicase hepatocyte proxy above."),
)
# Under limiting ATP compare trapped particles and VARS2 loading.
# Each binding removes one tRNA from charging even after release.
start: dict[Stock, Quantity] = {active: 1 * U, bound: 0 * U}


# DDX28 (UniProt Q9NUL7, RHEA:13065) supplies the matrix pool read by ValineParticle.
# Combine matrix entry and maturation into one effective transit. Count each completed chain
# once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "DDX28", active, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
