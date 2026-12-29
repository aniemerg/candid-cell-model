"""Human-GEM MAR05603 SLC1A5. Use translated precursor from
l04_tead1. doi:10.1038/s41467-024-50888-8 supports human ASCT2
trimeric architecture and three Na binding sites per substrate.
Select GEM's net one Na inward, borrowing from glutamine influx
in reconstituted hASCT2 (doi:10.1002/1873-3468.14224). Occupancy
alone does not resolve net flux. Restrict to the inward Na pulse.

Vary TEAD1 at fixed extracellular alanine and SNAT1 input. Follow
AARS1 charging, QARS1 substrate and Na pump demand. Count three
translated chains per assembled, trafficking, surface and retired
unit. Alanine uptake releases one glutamine.

MAR05619 adds external glutamine against internal serine, using
the substrate scope in doi:10.1177/24725552211030288. Borrow the
0.077 U ASCT1 serine scale for the inner face. Compare SHMT1
supply across glutamine pulses. Count one exported serine per
glutamine entering by this route, with both routes drawing on the
same trimer sites.

MAR05487. Select ASCT2 in view of the direct serine uptake
against glutamine in PMC7360689 Fig 3B. Retain inward Na drive as
for alanine entry, with the assumed 0.077 U serine scale on both
faces. A round of opposing neutral exchanges draws two Na while
returning the two amino acids. Compare SHMT1 and pump demand at
matched SNAT1 input and increasing external serine.

MAR08733. PMC3773703, human ASCT2 in oocytes,
external glutamine or alanine promoted D-serine efflux. Use that
carrier in a retinal glial pulse. Compare external D-serine for
GluD2 with varied glutamine and fixed SRR input. Keep L-serine
separate. Assume tenfold weaker internal access for D-serine
than for L-serine and the same inward Na coupling as for L-serine.

MAR05627 adds asparagine as a second glutamine counter-solute.
PMC7360689 Fig 3B shows both serine and asparagine uptake against
internal glutamine. Assume the GEM amino acid pairing also works
in reverse with inward sodium and equal internal Asn and Gln scales.
Compare NARS1 charging at fixed supply and count exported Asn in
the SLC6A14 bath. Omit other exchange pairings.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.contributions.l04_tead1 import precursor
from runs.contributions.l05_snat1 import glutamine, outside
from runs.contributions.l06_asct1 import serine, outside as ser_out
from runs.contributions.l08_grid2 import outside as ds_out
from runs.contributions.l10_srr import d_serine
from runs.contributions.l08_atb_histidine import asn, asn_out
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.contributions.l11_lat2 import alanine, outside_ala
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class AsctTwo(Component):
    source = (
        "Assume insertion and maturation in 1 T from complete chain "
        "sets. Each delivered trimer has three sites. Choose 1/T per "
        "site, 3 U sodium and 1 U alanine half scales and borrow "
        "SNAT1 0.3 U glutamine scale. Ignore anion conductance."
    )
    chain: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    ai: Stock = reads_amount(U)
    ao: Stock = reads_amount(U)
    qi: Stock = reads_amount(U)
    qo: Stock = reads_amount(U)
    si: Stock = reads_amount(U)
    so: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    do: Stock = reads_amount(U)
    kd = parameter(0.77 * U, within=(0.001, 1000))
    xi: Stock = reads_amount(U)
    xo: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    maturation = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    trimerize = cycle(rate=maturation * chain / 3,
                      per_cycle=[spend(3, chain), form(1, assembled)], publish_extent=True)
    _active = 3 * surface * no / (3 * U + no)
    _ao = ao / (1 * U)
    _qi = qi / (0.3 * U)
    _qo = qo / (0.3 * U)
    _so = so / (0.077 * U)
    _si = si / (0.077 * U)
    _di = di / kd
    _xi = xi / (0.3 * U)
    _capacity = turnover * _active / (1 + _ao + _qo + _so) / (1 + _si + _qi + _xi + _di)
    give_d_serine = cycle(
        rate=_capacity * _qo * _di,
        per_cycle=[move(1, qo, qi), move(1, di, do), move(1, no, ni)], publish_extent=True,
    )
    give_d_for_ala = cycle(
        rate=_capacity * _ao * _di,
        per_cycle=[move(1, ao, ai), move(1, di, do), move(1, no, ni)], publish_extent=True,
    )
    take_serine = cycle(
        rate=_capacity * _so * _qi,
        per_cycle=[move(1, so, si), move(1, qi, qo), move(1, no, ni)], publish_extent=True,
    )
    send_asn = cycle(
        rate=_capacity * _qo * _xi,
        per_cycle=[move(1, qo, qi), move(1, xi, xo), move(1, no, ni)], publish_extent=True,
    )
    take_glutamine = cycle(
        rate=_capacity * _qo * _si,
        per_cycle=[move(1, qo, qi), move(1, si, so), move(1, no, ni)], publish_extent=True,
    )
    take_alanine = cycle(
        rate=_capacity * _ao * _qi,
        per_cycle=[move(1, ao, ai), move(1, qi, qo), move(1, no, ni)], publish_extent=True,
    )


er, loaded, outbound, golgi, surface = (
    cell.stock(cytosol, stage + "_asct2_trimer", U)
    for stage in ("er", "loaded", "outbound", "golgi", "surface")
)
route = AsctTwo(chain=precursor, assembled=er, surface=surface, ai=alanine, ao=outside_ala,
                qi=glutamine, qo=outside, ni=sodium_in, no=sodium_out, si=serine, so=ser_out,
                xi=asn, xo=asn_out, di=d_serine, do=ds_out)
parts: tuple[Component, ...] = (
    route,
    coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("asct2_export"),
    coat.SurfaceDelivery(arrived=golgi, exposed=surface).named("asct2_delivery"),
    degradation(surface, 0.1 / T, source="Assume 10 T surface lifetime."),
)
start: dict[Stock, Quantity] = {p: 0 * U for p in (er, loaded, outbound, golgi, surface)}
