"""Let the Cx26:Cx32 connexon finish its journey: dock an opposing
hemichannel and pass the second messenger, against the Cx26 homomer.

R-HSA-190632 (Reactome human release 99, in R-HSA-190704 Oligomerization
of connexins into connexons) is the Connexin 26:Connexin 32 connexon in
the ER-Golgi intermediate compartment, GJB1 P08034 with GJB2 P29033. The
oligomerisation itself is in this cell: l11_ergic_connexin builds the
mixed connexon from folded Cx26 and Cx32 that have each come through
COPII, counting three of each subunit against six Cx26 in a homomer, and
carries it to the surface through the exocyst. That module says plainly
where it stops -- "Stop mixed carriers before docking or permeability" --
so the mixed connexon reached the plasma membrane and then did nothing.
This change gives it the activity, which is what the question turns on.

Which activity depends on this assembly. Junctional coupling. PMID
10231375 (Diez, Ahmad and Evans, Eur J Biochem 1999;262:142-8; guinea-pig
liver) followed heteromeric connexon assembly en route to the Golgi
apparatus, the plasma membrane and gap junctions, so the mixed connexon
is not a dead-end species: it docks and contributes to junctions, in liver
tissue, which is the same context as this cell's hepatocyte abundance
evidence. PMID 10646523 (J Neurochem 2000;74:711-20) is the companion
assembly analysis using Cx32 mutants from X-linked Charcot-Marie-Tooth
disease. Docking here follows the Cx26 route of l01_gjb2 exactly: the
surface connexon pairs with one opposing hexamer and the junction then
carries the second messenger both ways between this cell's cAMP pool and
the neighbouring pool of l03_gjc1.

How recruiting a limiting subunit affects that activity or a competing
use. Two ways, and they pull against each other. Cx26 is the subunit both
connexons need: l11_ergic_connexin already notes that mixed connexons
consume Cx26 before homomeric assembly, so a Cx32 pulse at fixed Cx26
converts six-Cx26 homomers into mixed connexons that each hold only three.
Before this change that conversion could only reduce coupling, because the
mixed product had no activity; now it redistributes coupling between two
channel types instead of destroying it, which is the qualitative
difference the implementation makes. The second competition is for the
partner: the opposing hexamer is the same `neighbor_gjb2_hexamer` cohort
that the Cx26 homomer docks with, so mixed and pure connexons compete for
apposed hemichannels on the neighbouring cell. That pool carried no
allocation policy for more than one demand, so one is added in its owner
l01_gjb2. Compare neighbouring cAMP, paired Cx26 junctions and exocyst
demand across Cx32 pulses at fixed folded Cx26.

Quantities. Measured, recorded, not converted: the primary human
hepatocyte GJB1 total of 1.44e+05 copies per cell (PMID 35579278 EV2 Tab3
row 3254) is whole-cell, with no ERGIC, surface or assembled fraction and
no copies-to-U mapping, and Cx32 supply already has an owner upstream, so
nothing is set from it. The GJB1 half-lives of 33.452 and 32.989 h (PMID
29449567 Data 2 row 7009) are gene-level and in hours with no mapping to
T; they are the shortest of the connexin rows this run has seen, which is
consistent with the known rapid turnover of gap junction proteins, but no
loss is set from them and none is added here, since the surface and
junction pools belong to l11_ergic_connexin and to this file respectively
and neither had a loss before. Borrowed from l01_gjb2 unchanged, so the
mixed and pure junctions are compared on equal terms: the docking hazard
at unit apposed hexamers and the junctional passage coefficient, with the
messenger treated as freely exchanging in both directions. Assumed: that a
mixed connexon docks and conducts like a pure Cx26 one. Heteromeric and
heterotypic connexin channels are known to differ in unitary conductance
and in what they pass, and PMID 10231375 establishes that the heteromer
reaches junctions without measuring its permeability, so equal rates are
the conservative choice and the first thing to replace; a lower mixed
permeability would make the Cx32 pulse reduce coupling, and a higher one
would raise it. Limiting cases: the junction is heterotypic here, mixed
against pure Cx26, because that is the only opposing cohort this cell
declares; a mixed-against-mixed junction is not represented. Only the cAMP
component is followed, as in l01_gjb2, so ions and larger permeants are
unresolved. Implemented without execution on an illustrative U,T scale;
silent until both connexins are supplied.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l01_gjb2 import opposing
from runs.contributions.l03_gjc1 import neighbor
from runs.contributions.l06_adrb1 import camp
from runs.contributions.l11_ergic_connexin import surface
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MixedJunction(Component):
    source = (
        "R-HSA-190632 with PMID 10231375, which followed heteromeric "
        "Cx26/Cx32 connexons in liver to the plasma membrane and to gap "
        "junctions, and PMID 10646523 for the companion assembly "
        "analysis. Borrow the l01_gjb2 Cx26 docking hazard and "
        "junctional passage coefficient unchanged, so the mixed and "
        "pure junctions are compared on equal terms; no permeability "
        "is reported for the heteromer. One opposing hexamer per "
        "junction, taken from the same apposed Cx26 cohort the homomer "
        "docks with, making the junction heterotypic. Each junction "
        "holds three Cx26 and three Cx32 on this side and six Cx26 "
        "opposite. Docking is irreversible here, as in l01_gjb2, and "
        "only the cAMP component crosses."
    )
    local: Stock = reads_amount(U)
    opposing: Stock = reads_amount(U)
    junction: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    docking = parameter(1 / (U * T), nonnegative=True)
    passage = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=docking * local * opposing,
                 per_cycle=[spend(1, local), spend(1, opposing), form(1, junction)],
                 publish_extent=True)
    send = flow(source=inside, target=outside, rate=passage * junction * inside, publish_total=True)
    receive = flow(source=outside, target=inside, rate=passage * junction * outside, publish_total=True)


# Three Cx26 and three Cx32 on this side of every junction, plus one opposing
# Cx26 hexamer. Count it in both connexin balances and in the apposed cohort.
junction = cell.stock(cytosol, "paired_mixed_gjb1_gjb2", U)
parts: tuple[Component, ...] = (
    MixedJunction(local=surface, opposing=opposing, junction=junction, inside=camp,
                  outside=neighbor).named("l11b_mixed_connexon_junction"),
)
start: dict[Stock, Quantity] = {junction: 0 * U}
