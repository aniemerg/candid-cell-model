"""Partition shared ER ceramide between UGT8 and CERT delivery.

Q16880 row 452948 (ISS), GO:0098553 and RHEA:13093. PMID 12925779
(CHOlec8 and human intestinal cells) supports ER access to UDP-galactose
through retention of a nucleotide sugar transporter. Use a finite lumenal
donor pulse, keeping the existing Golgi UDP-Gal pool separate. Membrane
addresses follow l12_osbp. ER UDP feeds ENTPD5. Donor import is implicit. GalCer transit belongs to l05_gba3.

Assume rapid leaflet equilibration and a shared substrate class accessible
to both routes. The synthetic activity absorbs the fraction with suitable
acyl chains. Compare equal donor pulses at different UGT8 abundances.
Count ER and Golgi ceramide, GalCer and sphingomyelin together.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l12_osbp import er
from runs.contributions.l02_uggt2 import udp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CeramideGalactosylation(Component):
    source = (
        "Q16880 GO:0003851. One galactosyl group per ceramide. At 1 U "
        "enzyme and donor assume the same 0.2/T effective rate as basal "
        "CERT delivery. Above a synthetic 1/T ceiling share proportionally."
    )
    enzyme: Stock = reads_amount(U)
    ceramide: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    galcer: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    activity = parameter(0.2 / (U * U * T), nonnegative=True)
    ceiling = parameter(1 / T, nonnegative=True)
    access = share(ceramide, capacity=ceiling * ceramide, grant=proportional)
    transfer = cycle(
        rate=activity * enzyme * donor * ceramide,
        per_cycle=[move(1, ceramide, galcer), move(1, donor, udp)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "er_active_ugt8", U)
donor = cell.stock(cytosol, "er_udp_galactose", U)
galcer = cell.stock(cytosol, "er_galactosylceramide", U)
synthase = CeramideGalactosylation(enzyme=active, ceramide=er, donor=donor, galcer=galcer, udp=udp)
supply = synthesis(active, 0.02 * U / T, source="Assume steady replacement in the ER at 1 U.")
loss = degradation(active, 0.02 / T, source="Borrow illustrative SGMS1 residence time of 50 T.")
parts: tuple[Component, ...] = (synthase, supply, loss)
# Track an added donor cohort and its products only.
start: dict[Stock, Quantity] = {active: 1 * U, donor: 0 * U, galcer: 0 * U}
