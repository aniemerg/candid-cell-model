"""R-HSA-5368279 and R-HSA-5389849. Follow the human 28S pathway alongside monosome
loading (PMC12265510). For the
timing of mtIF3 dissociation use R-HSA-5389839 (bovine inference).
Follow membrane-associated subunits with matrix-facing factors.
Choose mature 28S with MRPS2, MRPS27 and MRPS34 already present.
Their individual hepatocyte lifetimes cannot set 28S availability.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_gtpbp6 import small, mature_large
from runs.contributions.l03_mars2 import second
from runs.contributions.l03_mto1 import gdp
from runs.contributions.l03_mtif2 import active as mtif2, message
from runs.contributions.l03_terminal_arg import waiting
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_respiration import phosphate
from runs.contributions.l12_mocs1 import gtp
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class SmallSubunitInitiation(Component):
    source = (
        "Assume one each mtIF2 and mtIF3. Pool ligand recruitment "
        "before 39S recruitment. One GTP hydrolysis on productive joining. "
        "Match monosome 1 T step times at unit inputs, buffered water and H+."
    )
    ssu: Stock = reads_amount(U)
    lsu: Stock = reads_amount(U)
    third: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    mrna: Stock = reads_amount(U)
    initiator: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    recruit = parameter(1 / (U * U * U * U * T), nonnegative=True)
    hydrolysis = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=k * ssu * third,
                 per_cycle=[move(1, ssu, primed), spend(1, third)], publish_extent=True)
    # Assume uncommitted encounters can reverse over a unit
    # recruitment time. No loss of tRNA, GTP or message at this step.
    off = parameter(1 / T, nonnegative=True)
    dissociate = cycle(rate=off * primed,
                       per_cycle=[move(1, primed, ssu), form(1, third)], publish_extent=True)
    load = cycle(rate=recruit * primed * second * gtp * mrna * initiator,
                 per_cycle=[move(1, primed, loaded), spend(1, second), spend(1, gtp),
                            spend(1, mrna), spend(1, initiator)], publish_extent=True)
    join = cycle(rate=k * loaded * lsu,
                 per_cycle=[move(1, loaded, joined), spend(1, lsu)], publish_extent=True)
    release = cycle(rate=hydrolysis * joined,
                 per_cycle=[move(1, joined, ready), form(1, third), form(1, second),
                            form(1, gdp), form(1, pi)], publish_extent=True)


active = cell.stock(matrix, "active_mtif3", U)
primed = cell.stock(matrix, "mtif3_28s", U)
loaded = cell.stock(matrix, "mtif3_mtif2_gtp_fmet_mrna_28s", U)
joined = cell.stock(matrix, "mtif3_mtif2_gtp_fmet_mrna_55s", U)
# Niu PMID 35579278 EV2 Tab3 row 8977 median 21900 copies
# per primary hepatocyte (n=3), free fraction and ploidy unknown.
# Mathieson PMID 29449567 Data 2 row 6010 nondividing hepatocyte
# mean 47.14 and 47.747 h. Map locally at 10 min/T to free factor.
loss = 0.693147 / (47.4435 * 6 * T)
# MTIF3 (UniProt Q9H2K0, GO:0043024) supplies the matrix pool read by
# SmallSubunitInitiation.
# Reviewed human UniProtKB 2026_04 flags a transit peptide and mitochondrial location.
# Assume shared TOM, TIM23-PAM and MPP delivery to the matrix. Assume one available site per
# mature chain, with any partners permissive.
# The empty message cohort replaces the optional zero supply. The initial protein is
# unchanged.
expression_birth = expression_sources.supply(
    "MTIF3", active, 0 * U / T,
    source='Optional mtIF3 cohort.',
    route="matrix", existing_message=True,
)
parts: tuple[Component, ...] = (
    SmallSubunitInitiation(ssu=small, lsu=mature_large, third=active, second=mtif2, primed=primed,
                           loaded=loaded, mrna=message, initiator=second, ready=waiting, joined=joined,
                           gtp=gtp, gdp=gdp, pi=phosphate),
    Access(pool=primed).named("primed_28s_access"),
    Access(pool=active).named("mtif3_access"),
    Access(pool=message).named("terminal_arg_message_access"),
    Access(pool=second).named("fmet_f5c_access"),
    *expression_birth.parts,
    degradation(active, loss, source="MTIF3 hepatocyte half-life proxy above."),
)
# Limit 39S at fixed mtIF3. Each loaded 28S withholds one mtIF2,
# message and initiator from monosome loading. Both initiation
# factors remain occupied until the post-joining release step.
start: dict[Stock, Quantity] = {active: 0 * U, primed: 0 * U, loaded: 0 * U, joined: 0 * U}
start.update(expression_birth.start)
