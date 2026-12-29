"""Let a heavy trimer finish with both light chains and join the coat.

CPX-26726 (Complex Portal, human, ECO:0005544) is the endocytosis-mediating
clathrin complex in its mixed CLTA-CLTB form. Its references PMID 34970544,
36759616, 30975920 and 32907943 come from the packet and are read as data.

The listed stoichiometry, CLTA(2), CLTB(2), CLTC(3), is read here as a
lattice form carrying both light chains rather than as four light chains on
a three-legged triskelion: three heavy chains take three light chains, one
per leg (PMID 16968737, the count l11_clta and l11_cltc already use). So
the mixed complex is resolved as a trimer whose three legs carry both
isoforms, in the two compositions two-A-one-B and one-A-two-B.

What this deepens. l11_cltc states its own restriction plainly: homogeneous
A or B trimers, for tracking. Loading in l11_clta and l11_cltc therefore
runs one isoform all the way down a hub, and a leg once occupied by CLTA
can never sit beside a CLTB. This module adds the cross steps on the same
partially loaded hubs, so a hub that took one CLTA can take a CLTB next.
No existing cycle is changed and no clathrin state is redeclared.

Which component is limiting. Either light chain, and that is the point: in
the homogeneous-only cell a hub that starts with the scarcer chain stalls
half-loaded, because the only way forward is more of the same chain. With
the cross steps the scarcer chain limits only its own share of legs, and
free hubs are no longer stranded in a partly loaded state. Both free light
chain pools keep their single loading policies in their owners' files,
available_clta in l11_clta and available_cltb in l11_cltc, and the partly
loaded hubs get theirs with this change.

What competing assembly draws from the same stock. The two homogeneous
routes draw on exactly the stocks used here: l11_clta takes cltc_one_clta
and cltc_two_clta onward to the all-A triskelion and the l01_bridge
mitotic scaffold, and l11_cltc takes cltc_one_cltb and cltc_two_cltb
onward to the all-B lattice unit. Each cross step here competes with the
homogeneous step on the same hub, and all of them compete for the heavy
trimer pool that l11_clta declares with the cltc_hub_choice policy.

What the completed assembly does. A finished mixed trimer becomes a unit of
the exchangeable clathrin lattice of l08_ap1b, which is what Complex Portal
calls this form, endocytosis-mediating. That lattice supplies AP-1B
carriers and is returned by every AP-2 pit on scission, in l11_kiaa0319,
l11_ubqln2 and the cargo routes built on them, and l01_cltb mobilizes it
with CKAP5 and TACC3 for the spindle. Mixed units are not sent to the
l01_bridge route, which l11_clta reserves for the all-A form.

Counts. Each cross step spends one free light chain and fills one leg, so
every unit reaching the lattice carries three light chains, as before. What
changes is that the lattice no longer holds a uniform isoform split: the
aggregate of three light chains per unit stays exact, while the A and B
shares are the published extents of these cycles. The heavy chain count is
untouched, three per hub through every state.

Suggested comparison, not run here: supply both messages and vary their
ratio, then follow lattice supply, the all-A scaffold route and the
partly loaded hubs, against the homogeneous-only cell where one chain
alone cannot finish a hub.

Values. Measured and not mapped: hepatocyte half-lives of 40.986 and
38.275 h for CLTA, 47.637 and 40.54 h for CLTB and 71.504 and 72.123 h for
CLTC (PMID 29449567 Data 2 rows 914 to 916); whole-cell gene-level values
with no mapping to T, used here for nothing, since this module adds no
supply or loss and the free CLTB loss is owned in l11_cltb_supply. Also
measured: three light chains per heavy trimer (PMID 16968737). Borrowed:
the 1/(U T) loading rate per vacancy from l11_clta, with the same vacancy
multiplicity the existing cycles use, two for a hub with one leg filled and
one for a hub with two. Assumed: a leg accepts either isoform with equal
rate, which is the simplest reading of the existing statement that no
isoform bias was measured, and is the main replaceable approximation here;
both mixed compositions behave alike in the coat and enter the same lattice
pool, since nothing in this cell distinguishes them; exchange of an already
bound light chain is not modelled, so loading stays one way, as in both
homogeneous routes.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l08_ap1b import lattice
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_clta import light as clta, single as one_a, double as two_a
from runs.contributions.l11_cltc import light as cltb, single as one_b, double as two_b
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MixedLoading(Component):
    source = (
        "CPX-26726 with PMID 16968737 for three light chains per heavy "
        "trimer. Borrow the l11_clta 1/(U T) loading per vacancy and its "
        "vacancy multiplicity. Assume either isoform fits a free leg at "
        "the same rate, no measured bias being available, and no exchange "
        "of a bound chain. The completed mixed trimer is the "
        "endocytosis-mediating form, so it enters the exchangeable "
        "lattice and not the l01_bridge mitotic route."
    )
    one_a: Stock = reads_amount(U)
    one_b: Stock = reads_amount(U)
    two_a: Stock = reads_amount(U)
    two_b: Stock = reads_amount(U)
    mixed: Stock = reads_amount(U)
    clta: Stock = reads_amount(U)
    cltb: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    cross_a = cycle(rate=2 * loading * one_a * cltb,
                    per_cycle=[move(1, one_a, mixed), spend(1, cltb)], publish_extent=True)
    cross_b = cycle(rate=2 * loading * one_b * clta,
                    per_cycle=[move(1, one_b, mixed), spend(1, clta)], publish_extent=True)
    finish_a = cycle(rate=loading * mixed * clta,
                     per_cycle=[move(1, mixed, coat), spend(1, clta)], publish_extent=True)
    finish_b = cycle(rate=loading * mixed * cltb,
                     per_cycle=[move(1, mixed, coat), spend(1, cltb)], publish_extent=True)
    finish_two_a = cycle(rate=loading * two_a * cltb,
                         per_cycle=[move(1, two_a, coat), spend(1, cltb)], publish_extent=True)
    finish_two_b = cycle(rate=loading * two_b * clta,
                         per_cycle=[move(1, two_b, coat), spend(1, clta)], publish_extent=True)


mixed = cell.stock(cytosol, "cltc_one_clta_one_cltb", U)
parts: tuple[Component, ...] = (
    MixedLoading(one_a=one_a, one_b=one_b, two_a=two_a, two_b=two_b, mixed=mixed,
                 clta=clta, cltb=cltb, coat=lattice).named("l11_mixed_light_chain_loading"),
    # Both completions draw on the two-chain mixed hub. One policy, owned here.
    Access(pool=mixed).named("cltc_mixed_light_access"),
)
start: dict[Stock, Quantity] = {mixed: 0 * U}
