"""UPF-Q16763-O00762. APC/C-FZR1 retires its own E2 pair, UBE2C and UBE2S.

PMID 15558010 (Rape and Kirschner 2004, abstract read): in G1 the
APC/C-CDH1 drives autoubiquitination and proteasomal loss of UBE2C
(UbcH10). Substrates block this self-tagging without blocking E2
function. PMID 19822757 (Williamson et al. 2009, abstract read): UBE2C
starts K11 chains, UBE2S extends them, and both fall together through
APC/C-dependent degradation. PMID 18559889 disputes that UBE2C loss
switches the APC/C off by itself, so no oscillator is claimed.

l09_fzr1 docks charged UBE2C on APC/C-FZR1 to start cyclin B chains.
Here a docked UBE2C that has captured no cyclin can take its own
ubiquitin. Cyclin capture removes that docked form, which gives the
substrate protection. UBE2S is tagged as an ordinary client. UBE2S
extends both to four ubiquitins, the shared proteasome digests them,
and ubiquitin returns. At equal FZR1 vary late cyclin B and follow
free and charged E2, then Aurora A and CDC20 tagging, which draw on
the same E2. Count each E2 as free, charged, held, chain, bound or
digested. Active APC/C-FZR1 starts at zero, so the default cell is
unchanged. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fzr1 import (
    CyclinRecovery, CyclinTransfer, active, charged_c, charged_s, docked, ube2c, ube2s,
)
from runs.contributions.l09_turnover import free
from runs.contributions.l09_uba1 import ubiquitin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SelfTagging(Component):
    source = (
        "PMID 15558010, direction and substrate protection only. Assume "
        "0.25/T transfer of the donor ubiquitin onto docked UBE2C, a "
        "quarter of the 1/T transfer to captured cyclin in l09_fzr1 and "
        "half of the 0.5/T unproductive release."
    )
    docked: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    transfer = parameter(0.25 / T, nonnegative=True)
    tag = cycle(rate=transfer * docked,
                per_cycle=[move(1, docked, tagged), form(1, ligase)], publish_extent=True)


class SelfExtension(CyclinTransfer):
    source = (
        "PMID 19822757 supports loss of both E2s. Borrow the distributive "
        "1/(U U T) cyclin transfer of l09_fzr1 for each ubiquitin and its "
        "four-ubiquitin cutoff. Neither was measured for these clients."
    )


def _states(label: str) -> tuple[Stock, ...]:
    return tuple(cell.stock(cytosol, name, U) for name in (
        *(f"{label}_conjugated_ub{i}" for i in range(1, 5)),
        f"proteasome_{label}", f"{label}_peptide_equivalents",
    ))


c_states, s_states = _states("ube2c"), _states("ube2s")
parts: tuple[Component, ...] = (
    SelfTagging(docked=docked, ligase=active, tagged=c_states[0]).named("l09_apc_ube2c_self_tag"),
    SelfExtension(apc=active, current=ube2s, product=s_states[0], charged=charged_c,
                  idle=ube2c).named("l09_apc_ube2s_start"),
    *(SelfExtension(apc=active, current=chain[i], product=chain[i + 1], charged=charged_s,
                    idle=ube2s).named(f"l09_apc_{label}_extend_{i + 2}")
      for label, chain in (("ube2c", c_states), ("ube2s", s_states)) for i in range(3)),
    *(part for label, chain in (("ube2c", c_states), ("ube2s", s_states)) for part in (
        Delivery(extracted=chain[3], available=free, occupied=chain[4]).named(f"l09_deliver_{label}"),
        CyclinRecovery(bound=chain[4], free=free, products=chain[5],
                       ub=ubiquitin).named(f"l09_process_{label}"),
    )),
)
# Both E2 keep their policy and slow APC-independent loss in l09_fzr1.
start: dict[Stock, Quantity] = {s: 0 * U for s in (*c_states, *s_states)}
