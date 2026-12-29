"""The K63 chain on RagA becomes a GATOR1 anchor and keeps it GDP-loaded.

Q8N8N0, PMID 25936802 (Deng et al. 2015, Mol Cell, human cells): the
lysosome-anchored E3 RNF152 is a negative regulator of mTORC1 that puts
K63-linked ubiquitin on RagA in an amino-acid-sensitive way, mutating the
sites abolishes the effect and raises RagA-driven mTORC1 activation, the
chain generates an anchor that recruits the GAP complex GATOR1, and losing
RNF152 hyperactivates mTORC1 and protects cells from the autophagy that
amino acid starvation induces. The GO rows give positive regulation of
autophagy and lysosomal membrane from that study.

l09_raga ends at one ubiquitin on RagA-GDP held by RNF152. Carry it on: three
more charged UBE2D packages of l09_uba1 extend the chain to the four-unit
commitment proxy this cell uses, the ligase is released, the marked GDP form
recruits one assembled GATOR1 of l06_gator, and a lumped removal returns the
four ubiquitins to the free pool of l09_uba6.

So marked RagA now leaves the RNF152 complex and is held out of the reload
that l06_gator drives, which lowers active Rag, surface mTORC1 and the cargo
message it opens, and a starvation pulse that marks RagA also withdraws
GATOR1 from the GAP reaction on the pooled A/B-GTP. That withdrawal acts on
the other molecules in the opposite direction to the paper's point, which is
that the marked molecule itself is inactivated; here it already is, because
it is GDP-loaded and cannot reload while marked.

The RagA branch of l09_raga is off by default, its eligible parameter is
zero, so nothing runs until it is enabled. Compare surface mTORC1 and free
GATOR1 across that switch. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_gator import gator1, gdp
from runs.contributions.l08_pex5l_tag import e2
# l09_raga leaves the monoubiquitinated client on the ligase as its last state.
from runs.contributions.l09_raga import primed
from runs.contributions.l09_rnf152 import ligase
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uba1 import charged
from runs.contributions.l09_uba6 import ubiquitin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ChainExtension(Component):
    source = (
        "PMID 25936802 for the K63 linkage. No rate or chain length is "
        "reported. Borrow the 1 T transfer of l09_raga at unit charged E2 "
        "for each step and its four-unit commitment proxy, as used for "
        "other clients in this cell. The ligase stays on the client until "
        "the chain is complete, which is an assumption."
    )
    current: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    discharged: Stock = reads_amount(U)
    following: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    extend = cycle(rate=transfer * current * donor,
                   per_cycle=[move(1, current, following), move(1, donor, discharged)],
                   publish_extent=True)


class AnchorRelease(Component):
    source = (
        "PMID 25936802 for the anchor and the GATOR1 recruitment, with no "
        "affinity or rate. Assume the ligase leaves at 1/T once the chain "
        "is complete, one GATOR1 per marked RagA with the 1/(U T) binding "
        "and 2 T residence this cell uses for such contacts, and a slow "
        "0.05/T removal of the whole chain, twenty transfer times, since no "
        "deubiquitinase is identified. The four ubiquitins return to the "
        "free pool together and the receptor returns to the GDP pool, where "
        "l06_gator can reload it again."
    )
    finished: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    ub: Stock = reads_amount(U)
    departure = parameter(1 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    removal = parameter(0.05 / T, nonnegative=True)
    release = cycle(rate=departure * finished,
                    per_cycle=[move(1, finished, marked), form(1, ligase)], publish_extent=True)
    recruit = cycle(rate=binding * marked * gap,
                    per_cycle=[move(1, marked, held), spend(1, gap)], publish_extent=True)
    let_go = cycle(rate=escape * held, per_cycle=[move(1, held, marked), form(1, gap)])
    strip = cycle(rate=removal * marked,
                  per_cycle=[spend(1, marked), form(1, receptor), form(4, ub)],
                  publish_extent=True)


chain = tuple(cell.stock(cytosol, f"rnf152_raga_gdp_k63_ub{i}", U) for i in (2, 3, 4))
marked = cell.stock(cytosol, "raga_gdp_k63_ub4", U)
held = cell.stock(cytosol, "raga_gdp_k63_ub4_gator1", U)
stages = (primed, *chain)
parts: tuple[Component, ...] = (
    *(ChainExtension(current=stages[i], donor=charged, discharged=e2,
                     following=stages[i + 1]).named(f"l09_raga_k63_extend_{i + 2}")
      for i in range(3)),
    AnchorRelease(finished=chain[-1], ligase=ligase, marked=marked, gap=gator1, held=held,
                  receptor=gdp, ub=ubiquitin).named("l09_raga_k63_anchor"),
    *(Access(pool=s).named("l09_" + label + "_access") for s, label in (
        (marked, "raga_gdp_k63_ub4"), (held, "raga_gdp_k63_ub4_gator1"),
    )),
)
# Each chain state holds one RagA with its GDP, one RNF152 until release and
# as many ubiquitins as its name gives. The held state adds one GATOR1.
start: dict[Stock, Quantity] = {s: 0 * U for s in (*chain, marked, held)}
