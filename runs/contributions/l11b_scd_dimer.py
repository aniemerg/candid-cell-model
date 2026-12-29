"""Make the SCD desaturase work as the oligomer it is: two translated
chains pair, and only the pair desaturates.

R-HSA-8854942 (Reactome human release 99, in R-HSA-75105 Fatty acyl-CoA
biosynthesis) is the SCD dimer at the endoplasmic reticulum membrane, SCD
O00767. The enzyme's chemistry is in this cell: l11_scd1 desaturates
stearoyl-CoA to oleoyl-CoA on the di-iron centre, spending two reduced ER
cytochrome b5 and one O2 per double bond, and l10_palmitoleoyl runs the
palmitoyl-CoA reaction on the same enzyme. Both read the translated chain
`er_diiron_scd1` that l07_scd_pparg's PPARgamma-driven message supplies,
as a monomer. The oligomer was not represented.

Which process needs the assembled form, and the multiplicity. Both
desaturations, and two chains per unit. PMID 15610069 (Zhang, Yang and
Shi, Biochem J 2005;388:135-42) characterised human SCD2 -- the paralog
this cell carries separately as SCD5 in l06_scd5 -- as "an oligomeric
desaturase with improved stability and enzyme activity by cross-linking in
intact cells", so cross-linking the oligomer in living cells raised both
activity and stability relative to the uncross-linked enzyme. That is the
two-part result this change encodes: the dimer is the catalytic species,
and it is longer-lived than the free chain. Note what it does not settle:
the paper is about hSCD2, not the SCD1 gene product the Reactome complex
names, and it reports oligomer without fixing the order. Two chains per
unit is the Reactome state's multiplicity, and the transfer from the
paralog is the Reactome entry's own; both are recorded here rather than
treated as measured for SCD1.

Reusing the subunit pool, and what another component sees. The monomer
pool is not duplicated: dimerisation draws on the same `er_diiron_scd1`
that translation fills and that the chain's own retirement draws on, and
that pool now carries an allocation policy in its owner l11_scd1 for the
two demands. Both desaturase routes are rewired to read the dimer -- the
stearoyl reaction in l11_scd1 and the palmitoyl reaction in
l10_palmitoleoyl -- so the enzyme is the same species in both and the
monomer is catalytically silent, which is what "improved enzyme activity"
on assembly means here. The consequences run downstream through pools that
already exist: oleoyl-CoA to the LPC transfer of l06_scd5's partners,
palmitoleoyl-CoA to the LPA route of l10_palmitoleoyl, and in both cases
two reduced ER cytochrome b5 per double bond out of the pool that l02_sc5d
shares with lathosterol desaturation and that CYB5R3 recharges from NADH.
Halving the effective enzyme count by pairing therefore shows up as less
competition for reduced b5 and less monounsaturated acyl-CoA at the same
translation rate; compare SC5D flux and oleoyl transfer across SCD message
levels with and without pairing.

Quantities. Measured in direction only: the improvement in stability and
activity on cross-linking (PMID 15610069), with no fold change usable at
this scale. The packet's primary human hepatocyte SCD total of 1.12e+05
copies per cell (PMID 35579278 EV2 Tab3 row 2073) is whole-cell, with no
ER fraction, no assembled fraction and no copies-to-U mapping, and the
chain's amount is set by translation in l07_scd_pparg, so nothing is taken
from it. Assumed: the 1/(U T) pairing and 0.05/T separation, the docking
scale this cell uses, which makes the pairing a fast reversible
equilibrium rather than a commitment; and a 100 T dimer lifetime against
the 50 T l11_scd1 assumes for the chain, a twofold improvement standing in
for "improved stability" without a measured half-life. Limiting cases: the
dimer is written as a homodimer of SCD1 only, so the SCD1:SCD5 heteromer
that an oligomeric family might form is not represented, and l06_scd5
keeps its separate effective NADH-linked route; the di-iron centre, its
oxygen chemistry and the b5 stoichiometry stay exactly as the two existing
routes have them; and nothing here changes what either reaction does per
turnover, only which species does it. Implemented without execution on an
illustrative U,T scale.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l11_scd1 import active, dimer
from runs.protein_turnover import degradation


class DesaturaseDimerisation(Component):
    source = (
        "R-HSA-8854942 gives two SCD chains per unit. PMID 15610069 "
        "reports human SCD2 as an oligomeric desaturase whose "
        "cross-linking in intact cells improved both stability and "
        "enzyme activity, which is the basis for making the pair the "
        "catalytic species and the longer-lived one; the order is not "
        "fixed by that work and the paralog transfer is the Reactome "
        "entry's. Assume 1/(U T) pairing and 0.05/T separation, the "
        "docking scale used across this cell, so the two forms are a "
        "fast reversible equilibrium. Identical subunits, so the "
        "forward rate is written on the chain pool directly; the "
        "di-iron centre and the cofactor chemistry are untouched."
    )
    chain: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    separation = parameter(0.05 / T, nonnegative=True)
    join = cycle(rate=association * chain * chain / 2,
                 per_cycle=[spend(2, chain), form(1, pair)], publish_extent=True)
    split = cycle(rate=separation * pair, per_cycle=[spend(1, pair), form(2, chain)])


# Two SCD chains per dimer, counted in the same chain balance. The state and
# its starting amount are declared with the chain in l11_scd1, whose
# desaturation reads it, so the two files do not import each other.
parts: tuple[Component, ...] = (
    DesaturaseDimerisation(chain=active, pair=dimer).named("l11b_scd_dimerisation"),
    degradation(dimer, 0.01 / T, source=(
        "Assume a 100 T dimer lifetime against the 50 T l11_scd1 assumes for "
        "the free chain, a twofold improvement standing in for the improved "
        "stability PMID 15610069 reports on cross-linking. No half-life was "
        "measured. Both chains are retired with the dimer.")),
)
start: dict[Stock, Quantity] = {}
