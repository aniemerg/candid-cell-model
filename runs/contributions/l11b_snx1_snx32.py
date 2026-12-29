"""The third ESCPE-1 partner: SNX1:SNX32, built from a SNX32 pool the
SNX4 route also needs and a SNX1 pool two other dimers already share.

CPX-8837 (Complex Portal, human, ECO:0000353) is the SNX1-SNX32 sorting
nexin complex, one SNX1 Q13596 with one SNX32 Q86XE0. ESCPE-1 is a
SNX1-or-SNX2 BAR protein paired with SNX5, SNX6 or SNX32; this cell has
the first two pairings -- l01_snx6 makes SNX1:SNX6 and l01_snx5 makes
SNX1:SNX5, both of which run the same dynein and dynactin retrograde
route of l12_dctn1 with VPS26B cargo -- and it has SNX32, but only in the
other complex it belongs to: l11_snx32 pairs free SNX32 with SNX4 to
select apo-transferrin receptor and hand it to the EHD4 teams. The
ESCPE-1 pairing of SNX32 was missing.

What recruiting these components costs the pool of available subunits.
Both chains are contested, in different directions. SNX32 (`free_snx32`,
declared in l11_snx32) is now claimed by two complexes with different
destinations: the SNX4 pair sends transferrin receptor onward through
EHD4 to the endocytic recycling compartment, while this pair sends VPS26B
cargo retrograde on dynein. They are mutually exclusive uses of one
molecule, and that pool had no allocation policy for the two demands, so
one is added in its owner l11_snx32. SNX1 (`endosomal_free_snx1`,
declared in l01_snx6) is now shared three ways, by the SNX6, SNX5 and
SNX32 pairings, under the single `endosomal_snx1_access` policy that
l01_snx5 declared for it. So supplying SNX32 both takes SNX1 away from the
other two ESCPE-1 dimers and takes SNX32 away from the SNX4 route: at
fixed chains, the three ESCPE-1 variants and the SNX4 recycling route all
trade against each other.

What the assembly does for cargo motion. The same retrograde step the
other two variants take, kept distinct through delivery and motor release
as l01_snx5 does for its variant: the dimer packages selected VPS26B
cargo into a carrier, loads dynein and dynactin on the existing
microtubule lattice, spends one ATP per trip and releases the motor and
the coat on arrival. The consequence another component sees is the shared
motor and track: a third variant drawing on the same dynein, dynactin and
polymer means less of each for the others, and more combined delivery
when SNX32 is supplied. PMID 37322239 (Lopez-Robles et al., Nat Struct
Mol Biol 2023;30:958-69; cryo-EM and subtomogram averaging) is why the
dimer is the right unit to count: ESCPE-1 has a single-layer coat
organisation in which synergistic interactions between protomers,
phosphoinositides and cargo arrange amphipathic helices to drive tubule
formation. That coat tiles many protomers on one tubule, which this
implementation does not resolve -- it charges one dimer per carrier, as
the other two variants do -- so the subunit cost of a carrier is
understated here and the same way for all three, which is what keeps
them comparable. PMID 37089068 (Traffic 2023) and PMID 38033809 (Contact
2023) are reviews of these roles.

Quantities. Measured: none transferred. The packet gave hepatocyte
abundance and half-life rows for SNX6 with the sibling complex, not for
SNX32, and no abundance accompanied this one; SNX32 is in any case
brain-enriched, so a hepatocyte total would not set it. Borrowed, so the
three variants stay comparable: the 1/(U T) encounter and 2 T residence of
the SNX1:SNX6 heterodimer in l01_snx6, reused through its own component,
and the l12_dctn1 packaging, carrier residence, motor loading and one ATP
per trip at a 1 U track midpoint, reused through the same subclass path
l01_snx5 takes. Assumed: that the SNX32 variant traffics like the SNX5
and SNX6 variants and carries the same optional VPS26B cargo overlap --
PMID 37158588, which l11_snx32 already cites for SNX32's BAR association
with SNX4 and PX-dependent cargo recognition, establishes that SNX32 is a
competent BAR partner but not that its ESCPE-1 cargo set matches. That is
the main replaceable approximation. Limiting cases: no phosphoinositide
requirement and no multi-protomer coat, as above; and the dimer is
written as reversible association while the coat is not, so nothing here
represents the cooperativity the structure implies. Implemented without
execution on an illustrative U,T scale; silent until SNX32 is supplied.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l12_dctn1 as route
from runs.contributions.l01_snx6 import EndosomalHeterodimer, one
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_snx32 import free as snx32
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class VariantReturn(route.EndosomeReturn):
    source = (
        "Match the SNX6 and SNX5 variants exactly: 1 T packaging at "
        "unit inputs, 2 T carrier residence, unit motor loading and one "
        "ATP per trip at a 1 U track midpoint. No kinetic difference "
        "between the three ESCPE-1 partners is claimed; borrowing the "
        "same rates is what makes the competition for SNX1, for the "
        "motor and for the track a fair comparison rather than a "
        "built-in preference for one variant."
    )


# Each unit holds one SNX1 and one SNX32 through packaging and transport. Add
# both carrier states to the VPS26B and cargo totals; only traveling holds
# dynein and dynactin.
unit, carrier, traveling = states = tuple(cell.stock(cytosol, label, U) for label in (
    "endosomal_snx32_units", "snx32_vps26b_cargo", "snx32_vps26b_dynein_dynactin",
))
parts: tuple[Component, ...] = (
    # Packaging competes with dissociation on the dimer, and motor loading with
    # carrier return on the carrier. SNX1 keeps endosomal_snx1_access from
    # l01_snx5; SNX32 gets its policy in its owner l11_snx32 with this change.
    Access(pool=unit).named("snx1_snx32_access"),
    Access(pool=carrier).named("snx32_carrier_access"),
    EndosomalHeterodimer(receptor=one, sites=snx32, occupied=unit).named("snx1_snx32_pair"),
    VariantReturn(selected=route.held, nexin=unit, carrier=carrier, motor=route.dynein,
                  scaffold=route.dynactin, traveling=traveling, lattice=route.polymer,
                  coat=route.free, ready=route.mobile, atp=route.atp_c, adp=route.adp_c,
                  pi=route.phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
