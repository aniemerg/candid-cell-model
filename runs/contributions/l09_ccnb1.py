"""P14635. Extend the shared late mitotic pulse to overlap with
CDC20 activity on CDK1-associated cyclin. Count one CDK1 in every
intermediate until release and one cyclin through peptide output.
PMID 16921258 (Xenopus extracts) motivates dissociation before
proteolysis. Timing relative to individual transfers is assumed.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_ireb2 import cdk, pair
from runs.contributions.l09_fzr1 import charged_c, charged_s, ube2c, ube2s, tagged, early
from runs.contributions.l09_securin import paired
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CyclinDocking(Component):
    source = (
        "R-HSA-174120 PMID 11285280. One CDK1-cyclin B per APC-CDC20. "
        "Gate recruitment with the securin paired-domain proxy. At 0.5 U "
        "paired domains assume AURKA-like 1/(U T) encounter and 0.5/T "
        "escape. Only unbound kinase can mark IRP2 in this limit."
    )
    ligase: Stock = reads_amount(U)
    opposed: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    capture = parameter(2 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=capture * opposed * ligase * kinase,
                 per_cycle=[move(1, kinase, bound), spend(1, ligase)])
    escape = cycle(rate=off * bound, per_cycle=[move(1, bound, kinase), form(1, ligase)])


class CyclinCommitment(Component):
    source = (
        "Borrow l09_securin attachment factor and l09_fzr1 four-Ub "
        "representation (PMID 19822757). One UBE2C initiation, three "
        "UBE2S transfers at 1/(U T) each. Retain APC after initiation. "
        "Assume 1 T dissociation after tagging "
        "and route free tagged cyclin into existing proteasome capture."
    )
    current: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    tag = cycle(rate=transfer * current * charged,
                per_cycle=[move(1, current, modified), move(1, charged, idle)])


class CyclinRelease(Component):
    source = CyclinCommitment.source
    ligase: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    cdk: Stock = reads_amount(U)
    cyclin: Stock = reads_amount(U)
    release = parameter(1 / T, nonnegative=True)
    split = cycle(rate=release * held, per_cycle=[move(1, held, cyclin), form(1, cdk), form(1, ligase)],
                  publish_extent=True)


docked = cell.stock(cytosol, "apc_cdc20_cdk1_cyclin_b1", U)
chain = tuple(cell.stock(cytosol, f"cdk1_cyclin_b1_ub_{n}", U) for n in range(1, 5))
parts: tuple[Component, ...] = (
    Access(pool=pair).named("ccnb1_cdk1_access"),
    CyclinDocking(ligase=early, opposed=paired, kinase=pair, bound=docked),
    Access(pool=docked).named("cdc20_cyclin_b1_access"),
    *(CyclinCommitment(current=current, modified=product,
                       charged=charged_s if i else charged_c, idle=ube2s if i else ube2c)
      .named(f"cdc20_cyclin_b1_transfer_{i+1}")
      for i, (current, product) in enumerate(zip((docked, *chain[:-1]), chain))),
    CyclinRelease(ligase=early, held=chain[-1], cdk=cdk, cyclin=tagged),
)
start: dict[Stock, Quantity] = dict.fromkeys((docked, *chain), 0 * U)
