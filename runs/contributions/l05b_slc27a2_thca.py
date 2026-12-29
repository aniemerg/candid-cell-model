"""R-HSA-193743. THCA is activated to its CoA ester by SLC27A2, the
very long-chain synthetase, and this cell has that enzyme standing idle
for this substrate.

Both pieces are here. l06_thca_entry owns the cytosolic THCA pool, the
THCA-CoA ester, and the route onward through ABCD3 into the peroxisomal
racemase and oxidase steps; l05_fatp2 owns the cytosol-accessible
microsomal FATP2a cohort, SLC27A2, and uses it to activate palmitate,
saying in its own words that it excludes peroxisomal activation. The
reaction claimed here is that enzyme acting on the C27 bile acid
intermediate, and it is the assignment the event's own reference makes.

Which enzyme and which form. PMID 11980911 (Mihalik, Steinberg and
colleagues) distinguishes two members of this family in bile acid
synthesis: SLC27A2, the very long-chain acyl-CoA synthetase, activates
the C27 intermediate THCA, while SLC27A5 activates the C24 bile acids.
The form read here is the cytosol-accessible FATP2a cohort of l05_fatp2,
which matches the cytosolic THCA pool this acts on; the peroxisomal
activation of the same enzyme stays excluded, as there. Worth flagging
for the owner of l06_thca_entry rather than changing silently: its
SterolLigation applies the C24 enzyme, er_active_slc27a5, to this C27
substrate, citing the same paper that assigns C27 activation to
SLC27A2. Both routes now exist in the cell and draw on one THCA pool
under one policy, so the comparison is explicit instead of hidden, but
the attribution there is the thing to revisit.

What distinguishes the changed form. The free acid goes nowhere in this
cell; the thioester does. Only the CoA ester is carried into the
peroxisome by the ABCD3 dimer in l06_thca_entry, racemized by AMACR and
oxidized by ACOX2 toward the C24 bile acids, so activation is what makes
the intermediate eligible for every later step, including the taurine
and glycine conjugations downstream of them. Each activation also shifts
one free CoA into the thioester and one ATP to AMP plus pyrophosphate,
so it is felt in the CoA pool, the adenylate pool and the cytosolic
pyrophosphate pool, where the pyrophosphatases and the ADP-ribose route
in l05b_nudt5_atp spend it.

Assumed. The rate, by reuse: the bile acid ligase component of l06_baat
is reused unchanged, with its low-load 1/(U U U T) scale, so this route
runs at the same per-enzyme rate as the C24 activation and no measured
comparison between the two synthetases is carried here. PMID 10749848
and PMID 10479480, the event's other references, support the family's
activity on bile acid intermediates without supplying constants in these
units. Magnesium and protons buffered, as there.

Implemented and parse-checked only. Not exercised in a run.
"""

from cellmodel import Component, Quantity, Stock
from runs.contributions.l05_fatp2 import active as fatp2a
from runs.contributions.l06_baat import BileAcidLigase, amp, atp_c, free_coa, ppi
from runs.contributions.l06_thca_entry import acid, outer


class VeryLongChainLigation(BileAcidLigase):
    source = (
        "R-HSA-193743 with PMID 11980911: SLC27A2 activates the C27 "
        "intermediate THCA to its CoA ester. The l06_baat ligase "
        "component is reused unchanged, including its split of net "
        "conjugation at the thioester, its low-load 1/(U U U T) scale and "
        "its accounting of one CoA, one ATP, one AMP and one "
        "pyrophosphate per activation. Assumed: an equal per-enzyme rate "
        "to the C24 activation, since neither this paper nor the event's "
        "other references give constants in these units, and that the "
        "cytosol-accessible FATP2a fraction is the form that meets the "
        "cytosolic acid. The enzyme is read and retained, so no "
        "enzyme-substrate complex is counted. Magnesium and protons "
        "buffered."
    )


# Nothing is declared here. The acid and its ester keep their owner
# (l06_thca_entry, whose file now carries the one policy for the two
# components drawing on the acid), the enzyme l05_fatp2 with its own
# supply and loss, and the CoA, adenylate and pyrophosphate pools
# l06_baat and its neighbours.
parts: tuple[Component, ...] = (
    VeryLongChainLigation(ligase=fatp2a, bile=acid, carrier=free_coa, ester=outer,
                          donor=atp_c, spent=amp, phosphate=ppi,
                          ).named("l05b_slc27a2_thca_activation"),
)
# Supply THCA with CoA and ATP and compare FATP2a present or absent: the
# acid only reaches the peroxisomal route of l06_thca_entry as a
# thioester, so this is what decides how much of the C27 intermediate is
# eligible for the racemase and oxidase steps at all. Illustrative, since
# the rate is borrowed from the C24 activation.
start: dict[Stock, Quantity] = {}
