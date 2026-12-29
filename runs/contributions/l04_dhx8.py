"""From DHX38 ligation to product release and intron-lariat spliceosome.

Human P and ILS structures (doi:10.1038/s41422-019-0143-x) support
Prp22-dependent release of ligated exons while the intron is retained.
The upstream units are junction opportunities. Count one released
junction and one ILS opportunity per release. Add each separately to
unreleased P for the corresponding exon or intron balance. Do not
make another ACTB or ALDH2 RNA, EJC, U5 or U6. Spliceosomal particles
already return through l04_u46. DHX8 recycles immediately upon release.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l10_exchange as energy, l10_nak as ions, l12_dhx38 as prior
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class JunctionRelease(Component):
    source = (
        "Q14562 RHEA:13065. Assume one effective ATP hydrolysis per "
        "release, fast nuclear nucleotide exchange and 1 T for release "
        "at unit ATP and enzyme as in DHX38. Ignore water and protons."
    )
    enzyme: Stock = reads_amount(U)
    ligated: Stock = reads_amount(U)
    junction: Stock = reads_amount(U)
    lariat: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    release = cycle(
        rate=activity * enzyme * ligated * atp,
        per_cycle=[spend(1, ligated), spend(1, atp), form(1, junction),
                   form(1, lariat), form(1, adp), form(1, phosphate)],
        publish_extent=True,
    )


active = cell.stock(nucleus, "active_dhx8", U)
released = cell.stock(nucleus, "released_major_junctions", U)
ils = cell.stock(nucleus, "major_ils_opportunities", U)
parts: tuple[Component, ...] = (
    JunctionRelease(enzyme=active, ligated=prior.ligated, junction=released, lariat=ils,
                    atp=energy.atp_c, adp=energy.adp_c, phosphate=ions.phosphate_c),
    synthesis(active, 0.1 * U / T, source="Assume DHX38-like nuclear delivery."),
    degradation(active, 0.1 / T, source="Borrow 10 T DHX38 lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, released: 0 * U, ils: 0 * U}
