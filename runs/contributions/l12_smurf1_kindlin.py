"""Q9HCE7 on Q96AC1. SMURF1 retires kindlin-2 and integrins stay off.

PMID 28408404 (Wei et al., J Cell Biol 2017;216:1455-1471) carries this
signed edge and names the step: the E3 ligase Smurf1 interacts with
kindlin-2, promotes its ubiquitination and degradation, and so lowers
cellular kindlin-2 and inhibits integrin activation. The work spans CHO
cells for alphaIIbbeta3, fibroblasts for beta1, and Smurf1-knockout
mouse embryonic fibroblasts, which carry more kindlin-2 and show
stronger beta1 activation. The paper also reports that Smurf1 does not
degrade talin, which matters here because talin has its own route. No
rate, chain length or affinity is given, and a signed edge alone would
fix none of this.

What is built on. Active SMURF1 is here as the cytosolic ligase cohort
of l09_smurf1, which runs an explicit four-step ubiquitin ladder on
RUNX2; the charged ubiquitin packages of l09_fem1a and the finite
proteasome capacity of l09_turnover are the shared handles that module
uses as well. Kindlin-2 is here as the available cohort of l12_kindlin,
which ICAP-1 competes for and which l02_fermt2 also draws on. This
module tags available kindlin-2, delivers it to a proteasome slot and
processes it to peptide equivalents.

What changes for a downstream partner of FERMT2. Less available
kindlin-2 reaches the beta1 tail in l12_kindlin, so fewer
kindlin2_beta1 and kindlin2_beta1_actin units form and the migfilin
route of l01_migfilin and the second kindlin cohort of l02_fermt2 see a
smaller pool, which is the integrin-activation direction the source
measures. The talin head route of l01_talin_head is deliberately left
alone, since the source states that Smurf1 does not degrade talin. Each
tag spends one charged ubiquitin package and each client occupies one
proteasome slot until it is processed.

Values. Measured in the source: the interaction, the ubiquitination,
the fall in kindlin-2 level, the rise in beta1 activation on Smurf1
loss, and that talin is spared. Not in it: any rate, chain length, or
which kindlin-2 state is the substrate. Borrowed: Tagging from l09_spop
at its 1/(U^2 T) commitment, Delivery from l09_erad at 0.5/(U T) and
Process from l09_turnover, the same chain the cytosolic CRL3 client of
l09_kbtbd7 uses. Assumed: the available, tail-free cohort is the
substrate, the conservative choice since the source does not separate
the states, and one pooled commitment step rather than the explicit
four-stage ladder l09_smurf1 builds for RUNX2, with chain length
absorbed into that coefficient. The hepatocyte half-lives of 156.033 and
159.92 h for Q96AC1 (PMID 29449567 Data 2 row 6977) are not converted:
no hours-to-T mapping exists here, those are gene-level figures from
non-dividing liver cells rather than from this route, and kindlin-2 has
no other loss term in this cell that they could calibrate.

Implemented and parse-checked only; not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_smurf1 import active
from runs.contributions.l09_spop import Tagging
from runs.contributions.l09_turnover import Access, Process, free as slots
from runs.contributions.l12_kindlin import free as kindlin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class KindlinTagging(Tagging):
    source = (
        "PMID 28408404: Smurf1 interacts with kindlin-2 and promotes "
        "its ubiquitination and proteasomal degradation. Direction "
        "only; no rate or chain length is reported. Keep the l09_spop "
        "1/(U^2 T) commitment with one charged package per client, as "
        "the cytosolic route of l09_kbtbd7 does, and pool the chain "
        "into that one step rather than repeating the four explicit "
        "stages l09_smurf1 builds for RUNX2. The ligase is retained "
        "and keeps working on its other clients."
    )


tagged = cell.stock(cytosol, "smurf1_tagged_kindlin2", U)
busy = cell.stock(cytosol, "proteasome_kindlin2", U)
products = cell.stock(cytosol, "kindlin2_peptide_equivalents", U)
parts: tuple[Component, ...] = (
    KindlinTagging(ligase=active, donor=donor, client=kindlin,
                   tagged=tagged).named("l12_smurf1_tag_kindlin2"),
    Delivery(extracted=tagged, available=slots, occupied=busy).named("l12_deliver_kindlin2"),
    Process(bound=busy, free=slots, products=products).named("l12_process_kindlin2"),
    Access(pool=tagged).named("l12_tagged_kindlin2_access"),
)
# Available kindlin-2 is spent by beta1 recruitment in l12_kindlin, by
# l02_fermt2 and by this tagging, so its owner now carries the one
# allocation policy for it. SMURF1, the ubiquitin donor and the
# proteasome capacity keep their own owners and policies.
# Compare kindlin2_beta1, migfilin capture and free proteasome capacity
# across active SMURF1 at fixed kindlin-2 and beta1 tails.
start: dict[Stock, Quantity] = {s: 0 * U for s in (tagged, busy, products)}
