"""CPX-2373 and PMID 37418517. Human TFIIIC220 connects promoter
recognition modules. Human TRR-TCT3-2 was used in reconstitution.
Assume one GTF3C1, one GTF3C2 and a complement of C3/C4/C5/C6 per
assembly. Zero multiplicities in CPX are unresolved. Whole hepatocyte
totals (PMID 35579278) do not determine free nuclear fractions.

Reallocate an illustrative subset of tRNA templates to unprimed
TRR-TCT3-2 and 5S sites to TFIIIA-bound templates lacking TFIIIC.
Resolve occupancy until TFIIIB loading, then recycle TFIIIC. For the
type 2 route the handoff supplies BRF1/TBP and still requires BDP1.
Track tRNA product in shared leader removal without asserting identity
after pooling. For type 1 assume complete TFIIIB recruitment before
l05_rpl5 transcription. Follow 5S delivery to RPL5 at fixed Pol III.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions import l07_bdp1 as b, l05_rpl5 as five
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class Bridge(Component):
    source = "Assume concerted assembly at 1/T at unit partners. Retain the assembled pool."
    c1: Stock = reads_amount(U)
    c2: Stock = reads_amount(U)
    others: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    assemble = cycle(rate=binding * c1 * c2 * others,
                     per_cycle=[move(1, others, active), spend(1, c1), spend(1, c2)])


class TfiiicRecruitment(Component):
    source = "Borrow BDP1 unit encounter and assume a 1 T promoter residence until handoff."
    active: Stock = reads_amount(U)
    template: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    off = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=b.loading.assembly * active * template,
                 per_cycle=[move(1, template, bound), spend(1, active)])
    handoff = cycle(rate=off * bound, per_cycle=[move(1, bound, ready), form(1, active)],
                    publish_extent=True)


c1, c2, others, active, arg, arg_bound, rrna, rrna_bound = (cell.stock(nucleus, key, U) for key in (
    "available_gtf3c1", "available_gtf3c2", "tfiiic_3456_sets", "free_tfiiic",
    "trr_tct3_2_bare", "tfiiic_trr_tct3_2", "tfiiia_5s_before_tfiiic", "tfiiic_5s",
))
parts: tuple[Component, ...] = (
    Bridge(c1=c1, c2=c2, others=others, active=active),
    Access(pool=active).named("tfiiic_access"),
    TfiiicRecruitment(active=active, template=arg, bound=arg_bound, ready=b.incomplete).named("tfiiic_arg"),
    TfiiicRecruitment(active=active, template=rrna, bound=rrna_bound, ready=five.sites).named("tfiiic_5s"),
    *(part for chain, name in ((c1, "gtf3c1"), (c2, "gtf3c2")) for part in (
        Access(pool=chain).named(name + "_access"),
        synthesis(chain, 0 * U / T, source="Conditional imported subunit."),
        degradation(chain, 0.05 / T, source="Borrow unassembled BDP1 lifetime."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (c1, c2, others, active, arg, arg_bound, rrna, rrna_bound)}


# GTF3C1 (UniProt Q12789, GO:0000995) supplies the nucleus pool read by Bridge.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "GTF3C1", c1, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)


# GTF3C2 (UniProt Q8WUA4, GO:0000995) supplies the nucleus pool read by Bridge.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth_gtf3c2 = expression_sources.replace_supply(
    parts, "GTF3C2", c2, route="nuclear", existing_message=True,
)
parts = expression_birth_gtf3c2.parts
start.update(expression_birth_gtf3c2.start)
