"""Optional factor and nucleotide consumption by complete human chains.

Set USE_FACTORS before loading the selected protein contributions. The
existing gene-specific source still decides whether translation occurs.
Retain its initiation, engagement, product, nominal completion speed
and public completion extent. Use the same one-ribosome bookkeeping
with either direct starts or the additional Met-tRNAi route.

RefSeq Select coding spans and UniProt human lengths agree. Each new
residue after the initiator needs delivery and translocation. Model one
EEF1A1-GTP to EEF1A1-GDP transition, plus one free EEF2 using free GTP
and returning as EEF2-GDP. Count two phosphates. Do not charge a second
free GTP for the one carried by EEF1A1. Its replacement GTP is charged
by the separate loading routes. See doi:10.1038/s41586-023-05908-w,
PMID 30517857, Reactome R-HSA-156915, l06_eef1b and l06_ile_delivery.

One cycle sums L-1 productive visits to each factor for a chain of
length L. The final translocation exposes the stop. This is a balance of
continuous fluxes over many ribosomes. It cannot resolve the time within
a chain at which each GTP was used or distinguish individual codons.
Treat charged elongator tRNAs as available. Omit unsuccessful decoding,
termination, aborts and recycling costs. This route is separate from
the individual residue examples. Only the factor pools are shared.

The serial law adds delays for each limiting resource. The coincident
law multiplies independent availability factors. Both are illustrative
sensitivity models that recover the nominal speed in excess substrate.
Neither the response nor the half amounts are measured per gene. Shared
allocation can further reduce the actual rate. A factor may start at
zero. Without a source of loaded EEF1A1 the ribosome remains engaged.

Rows give accession, coding transcript, length, effective EEF1A1-GTP
half amount (U) and the assumed response law.
"""
from cellmodel import Quantity, Stock, U, cycle, form, function, move, parameter, reads_amount, spend


USE_FACTORS: frozenset[str] = frozenset()
CLIENTS = {
    'ACOT13': ('Q9NPJ3', 'NM_018473.4', 140, 0.05, 'serial'),
    'ACSBG1': ('Q96GR2', 'NM_015162.5', 724, 0.05, 'serial'),
    'ACSBG2': ('Q5FVE4', 'NM_030924.5', 666, 0.05, 'serial'),
    'ACSL3': ('O95573', 'NM_004457.5', 720, 0.05, 'serial'),
    'AHCY': ('P23526', 'NM_000687.4', 432, 0.05, 'serial'),
    'AK1': ('P00568', 'NM_000476.3', 194, 0.05, 'serial'),
    'EPOP': ('A6NHQ4', 'NM_001130677.2', 379, 0.05, 'serial'),
    'ETNK2': ('Q9NVF9', 'NM_018208.4', 386, 0.05, 'serial'),
    'EZH1': ('Q92800', 'NM_001991.5', 747, 0.05, 'serial'),
    'GK2': ('Q14410', 'NM_033214.3', 553, 0.05, 'serial'),
    'GK3': ('Q14409', 'NM_001395953.1', 553, 0.05, 'serial'),
    'GLYATL2': ('Q8WU03', 'NM_145016.4', 294, 0.05, 'serial'),
    'GMPS': ('P49915', 'NM_003875.3', 693, 0.05, 'serial'),
    'GNMT': ('Q14749', 'NM_018960.6', 295, 0.05, 'serial'),
    'MAT2A': ('P31153', 'NM_005911.6', 395, 0.05, 'serial'),
    'MAT2B': ('Q9NZL9', 'NM_013283.5', 334, 0.05, 'serial'),
    'MTF2': ('Q9Y483', 'NM_007358.4', 593, 0.05, 'serial'),
    'PDE3A': ('Q14432', 'NM_000921.5', 1141, 0.05, 'serial'),
    'PDE8A': ('O60658', 'NM_002605.3', 829, 0.05, 'serial'),
    'PHF19': ('Q5T6S3', 'NM_015651.3', 580, 0.05, 'serial'),
    'SGPP2': ('Q8IWX5', 'NM_152386.4', 399, 0.05, 'serial'),
    'SLC27A3': ('Q5K4L6', 'NM_024330.4', 683, 0.05, 'serial'),
    'SUZ12': ('Q15022', 'NM_015355.4', 739, 0.05, 'serial'),
    'THEM4': ('Q5T1C6', 'NM_053055.5', 240, 0.05, 'serial'),
}


@function(units_of="nominal")
def serial_speed(nominal: Quantity, a: Quantity, b: Quantity, g: Quantity,
                 ka: Quantity, kb: Quantity, kg: Quantity) -> Quantity:
    if min(a.value, b.value, g.value) <= 0:
        return 0 * nominal
    return nominal / (1 + ka.value/a.value + kb.value/b.value + kg.value/g.value)


def translating(gene, **wiring):
    """Replace the existing completion event for the selected chain only."""
    from runs.contributions.translation import Translation
    if gene not in USE_FACTORS:
        return Translation(**wiring)

    from runs.contributions.l02_eef1a1 import loaded
    from runs.contributions.l06_eef1b import inactive
    from runs.contributions.l06_eef2 import active
    from runs.contributions.l06_ile_delivery import spent_factor
    from runs.contributions.l10_nak import phosphate_c
    from runs.nucleotide_pools import gtp

    accession, reference, length, half, response = CLIENTS[gene]
    visits = length - 1

    class Elongation(Translation):
        source = (
            f"{gene} {accession} {reference}. Sum {visits} productive cycles of "
            f"each elongation factor with {response} availability. Assumptions "
            "and sources in runs.elongation_costs."
        )
        delivering: Stock = reads_amount(U)
        spent_delivery: Stock = reads_amount(U)
        translocating: Stock = reads_amount(U)
        spent_translocation: Stock = reads_amount(U)
        nucleotide: Stock = reads_amount(U)
        phosphate: Stock = reads_amount(U)
        half_a = parameter(half * U, within=(0.001, 1000))
        half_b = parameter(0.25 * U, within=(0.001, 1000))
        half_g = parameter(0.5 * U, within=(0.001, 1000))
        if response == "serial":
            _speed = serial_speed.of(
                Translation.turnover, delivering, translocating, nucleotide, half_a, half_b, half_g,
            )
        else:
            _speed = (
                Translation.turnover * delivering / (half_a + delivering)
                * translocating / (half_b + translocating)
                * nucleotide / (half_g + nucleotide)
            )
        complete = cycle(
            rate=_speed * Translation.engaged,
            per_cycle=[
                move(1, Translation.engaged, Translation.free), form(1, Translation.product),
                move(visits, delivering, spent_delivery),
                move(visits, translocating, spent_translocation),
                spend(visits, nucleotide), form(2 * visits, phosphate),
            ],
            publish_extent=True,
        )

    return Elongation(
        delivering=loaded, spent_delivery=inactive,
        translocating=active, spent_translocation=spent_factor,
        nucleotide=gtp, phosphate=phosphate_c, **wiring,
    )
