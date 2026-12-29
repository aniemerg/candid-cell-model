"""MAR00719 RHEA:49614. In the low-load serine pathway compare
PSAT1 reverse flux at equal glutamate with and without the PHGDH
side reaction. One C5 leaves the shared acceptor pool and one NADH
is oxidized, opposing 3PG oxidation. Keep the D form separate from
L-2HG and from mitochondrial repair in the absence of a shuttle.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_nadc3 import d2hg
from runs.contributions.l10_phgdh import branch, phgdh, keto, nad, nadh


class SideReduction(Component):
    source = (
        "PMID 25406093 recombinant human PHGDH apparent Km 0.26 mM "
        "for 3PG and 10.1 mM for alpha-ketoglutarate. Scale the dilute "
        "oxidation coefficient by the inverse Km ratio, assuming equal "
        "turnover and cofactor dependence for this estimate. Keep "
        "substrate loads low to neglect site competition. H+ buffered."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    relative = parameter(0.26 / 10.1, nonnegative=True)
    reduce = cycle(rate=relative * branch.oxidation * enzyme * substrate * reduced,
                   per_cycle=[move(1, substrate, product), move(1, reduced, oxidized)],
                   publish_extent=True)


parts: tuple[Component, ...] = (
    SideReduction(enzyme=phgdh, substrate=keto, product=d2hg, reduced=nadh, oxidized=nad),
)
start: dict[Stock, Quantity] = {}
