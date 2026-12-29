"""The CLTA triskelion had only a mitotic fate. Give it the endocytic one
the complex is named for, against the mitotic bridge and the CLTB variant.

CPX-26707 (Complex Portal, human, ECO:0005544) is the clathrin
endocytosis-mediating complex, CLTA variant: three CLTA P09496 and three
CLTC Q00610. Both halves are in this cell. l11_cltc translates the heavy
chain, trimerises it into `available_cltc_trimer` and loads three CLTB
onto it to make one exchangeable lattice unit; l11_clta translates CLTA
and loads three of them onto the same hub, giving `cltc_three_clta`. But
that fully loaded CLTA triskelion had exactly one destination: TACC3
recruitment into the `clta_cltc_tacc3_ready` scaffold that l01_bridge uses
to protect kinetochore fibres (CPX-26706). The endocytic coat that this
complex is named for was fed only by the CLTB variant. This change adds
the missing step, so a completed CLTA triskelion can also enter the
exchangeable coat.

Which component is limiting, and what competing assembly draws from the
same stock. Two stocks, each contested three ways. The heavy-chain hub
`available_cltc_trimer` is where the variants diverge: l11_cltc loads CLTB
onto it for the exchangeable lattice and l11_clta loads CLTA onto it for
this route, so the hub is the component that decides which complex gets
built and the CLTB variant is the direct competing assembly. The partly
filled hubs are contested too -- l11_mixed_triskelion loads CLTB onto hubs
that already carry one or two CLTA -- so a triskelion can still end up
mixed rather than either pure variant. Then the finished CLTA triskelion
itself is contested: TACC3 recruitment takes it to the mitotic bridge and
this route takes it to the coat, and that pool had no allocation policy
for the two demands, so one is added in its owner l11_clta. Free CLTA is
the other limit, drawn on by all three loading steps.

What the completed assembly does. It becomes one exchangeable unit of the
coat pool `l08_ap1b` owns, and from there everything the coat already
drives: ApTwoSeed (l11_ap2_seed) nucleates a pit from one lattice unit and
two AP-2:PIP2 pairs, EPN3 matures it into the shared competent pit, and
cargo selection draws on that pit for EGFR (l09_epsin_egfr), DNER
(l11_dner), the transferrin receptor (l11_ap2m1) and the engaged EPH:EFN
complex (l11b_eph_efn_uptake); DNM1 scission then releases the coat and
DNAJC6 with HSPA8 strip it back to this same lattice pool. So supplying
CLTA rather than CLTB, or sparing the triskelion from TACC3, raises
endocytic capacity for every one of those cargoes, and the material is
accounted the whole way round.

Quantities. Measured and used as a ratio only: the non-dividing primary
human hepatocyte half-lives of PMID 29449567 (Data 2), CLTA 40.986 and
38.275 h (row 914) and CLTC 71.504 and 72.123 h (row 916), gene-level and
whole-cell. Hours are not equated with T and no lifetime is read off
them; what is used is that the light chain turns over about 1.8 times
faster than the heavy chain, which is applied to the 10 T free-chain
lifetime l11_cltc already assumes for unassembled CLTC to give 0.2/T for
free CLTA. That loss did not exist before -- free CLTA could only be
consumed by loading -- so this adds it rather than duplicating one, and
CLTA is translated, so no synthesis is added beside its Translation. The
complex's references (PMID 34970544, PMID 30975920, PMID 36759616, PMID
32907943) and its ECO:0005544 code establish the 3:3 composition that
l11_cltc and l11_clta already count, not kinetics. Borrowed: the 1/T
maturation scale of l11_cltc for entry into the coat. Assumed: that a
CLTA triskelion is interchangeable with a CLTB one in the exchangeable
lattice, which is what lets one pool stand for both and is the main
replaceable approximation here -- the light chains are known to differ in
their regulatory contacts, and resolving that would need two lattice
pools. Limiting cases: entry is one-way, as the CLTB route's completion
also is, so a unit in the coat is not traced back to its light-chain
variant and cannot be returned to the CLTA triskelion pool; and nothing
here distinguishes a coat unit's variant downstream. Implemented without
execution on an illustrative U,T scale.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_ap1b import lattice
from runs.contributions.l11_clta import full, light
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class CltaCoatEntry(Component):
    source = (
        "CPX-26707, the endocytosis-mediating clathrin complex with "
        "three CLTA and three CLTC. The triskelion is already complete "
        "when it reaches this step, so entry into the exchangeable coat "
        "is a partition and not an assembly: written first-order at the "
        "1/T maturation scale l11_cltc uses for the CLTB route, with "
        "the adaptor and membrane contacts that actually recruit a "
        "triskelion to a pit absorbed into the coefficient, since "
        "ApTwoSeed downstream already spends one lattice unit per "
        "nucleation and would double them. One-way, as the CLTB "
        "completion is: a unit in the coat keeps no record of its "
        "light-chain variant. It competes directly with the TACC3 "
        "recruitment in l11_clta for the same finished triskelion, "
        "which is the mitotic-versus-endocytic choice."
    )
    triskelion: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    maturation = parameter(1 / T, nonnegative=True)
    enter = cycle(rate=maturation * triskelion,
                  per_cycle=[move(1, triskelion, coat)], publish_extent=True)


# No new stock: this route moves finished CLTA triskelia, declared in l11_clta,
# into the exchangeable coat pool declared in l08_ap1b. The competing mitotic
# draw stays in l11_clta; the triskelion pool's single policy is
# clta_triskelion_access, declared in l01_hip1r_clta.
parts: tuple[Component, ...] = (
    CltaCoatEntry(triskelion=full, coat=lattice).named("l11b_clta_coat_entry"),
    degradation(light, 0.2 / T, source=(
        "Free CLTA had no loss. PMID 29449567 Data 2 gives non-dividing "
        "hepatocyte half-lives of 40.986 and 38.275 h for CLTA (row 914) "
        "against 71.504 and 72.123 h for CLTC (row 916), gene-level and "
        "whole-cell. Hours are not mapped to T; the ratio, about 1.8-fold "
        "faster light-chain turnover, is applied to the 10 T free-chain "
        "lifetime l11_cltc assumes for unassembled CLTC. Loaded CLTA is "
        "retired with its triskelion, not here.")),
)
start: dict[Stock, Quantity] = {}
