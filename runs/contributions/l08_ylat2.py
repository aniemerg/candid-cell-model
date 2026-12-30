"""Conditional surface 4F2hc:y+LAT2 pulse using shared gradients.

Q92536 RHEA:70831 assigns leucine + sodium inward per arginine outward.
PMID 10903140 supports the heterodimer and exchange direction. PMID
16785209, Xenopus oocyte transport, gives apparent Km scales 185 and
201 micromolar for arginine and leucine. Borrow them at 100 micromolar/U
for both sides, without claiming a measured intracellular affinity.
MAR05578 adds Na-independent cation exchange. Assume each isoform
can exchange arginine with lysine at the arginine affinity scale.
Compare KARS1 charging during a BTD pulse with low sodium. Each
arginine exported for lysine leaves both sodium pools unchanged.
MAR05579 adds lysine:ornithine exchange. Compare ORC1 delivery
when the external ornithine shared with CAT3 rises. Assume equal
cation binding scales at each site and equal limiting turnover.
MAR05832 adds alanine plus sodium for lysine. Borrow the 1 U
alanine scale from ASCT2. Compare KARS1 charging against AARS1 at
fixed external alanine, summing net cationic losses for Na gain.
Use independent competition on the two faces and a shared sodium
permission factor for neutral pairs. Assume cation occupancy can
exclude a neutral ligand even during a transient sodium shortage.
MAR07102 enables neutral histidine instead of leucine on either
isoform. Assume a shared 2.01 U histidine midpoint by analogy to
y+LAT2 leucine. Compare CARNS1 and ARG1 as bath leucine varies.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_arg1 import arginine
from runs.contributions.l08_snat5 import his, bath as hist_out
from runs.contributions.l08_cat1 import bath, lys_c, lys_out, ornithine, orn_outside
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.contributions.l11_lat2 import leucine, outside_leu, alanine, outside_ala
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


def exchange_type(affinity: Quantity):
    class YLatExchange(Component):
        source = (
            "Assume a common saturating denominator and equal volumes. "
            "Equal opposing concentration products yield zero requested net "
            "exchange. Sodium scale is the 3 U bath reference. Assume "
            "maximum directional rate 1 U/T per active heterodimer U."
        )
        carrier: Stock = reads_amount(U)
        ai: Stock = reads_amount(U)
        ao: Stock = reads_amount(U)
        li: Stock = reads_amount(U)
        lo: Stock = reads_amount(U)
        ni: Stock = reads_amount(U)
        no: Stock = reads_amount(U)
        ali: Stock = reads_amount(U)
        alo: Stock = reads_amount(U)
        kal = parameter(1 * U, within=(0.001, 1000))
        oi: Stock = reads_amount(U)
        oo: Stock = reads_amount(U)
        ki: Stock = reads_amount(U)
        ko: Stock = reads_amount(U)
        hi: Stock = reads_amount(U)
        ho: Stock = reads_amount(U)
        kh = parameter(2.01 * U, within=(0.001, 1000))
        ka = parameter(1.85 * U, within=(0.001, 1000))
        kl = parameter(affinity, within=(0.001, 1000))
        kn = parameter(3 * U, within=(0.001, 1000))
        activity = parameter(1 / T, nonnegative=True)
        _in = 1 + (ai + oi + ki) / ka + li / kl + hi / kh + ali / kal
        _out = 1 + (ao + oo + ko) / ka + lo / kl + ho / kh + alo / kal
        _available = activity * carrier / ka / _in / _out
        import_orn = cycle(rate=_available * oo * ki / ka,
                           per_cycle=[move(1, oo, oi), move(1, ki, ko)], publish_extent=True)
        export_orn = cycle(rate=_available * oi * ko / ka,
                           per_cycle=[move(1, oi, oo), move(1, ko, ki)], publish_extent=True)
        lys_entry = cycle(rate=_available * ai * ko / ka,
                          per_cycle=[move(1, ai, ao), move(1, ko, ki)], publish_extent=True)
        lys_exit = cycle(rate=_available * ao * ki / ka,
                         per_cycle=[move(1, ao, ai), move(1, ki, ko)], publish_extent=True)
        _free = _available / (kn + ni + no)
        _scale = _free / kl
        ala_entry = cycle(rate=_free * ki * alo * no / kal,
                          per_cycle=[move(1, ki, ko), move(1, alo, ali), move(1, no, ni)], publish_extent=True)
        ala_exit = cycle(rate=_free * ko * ali * ni / kal,
                         per_cycle=[move(1, ko, ki), move(1, ali, alo), move(1, ni, no)], publish_extent=True)
        his_entry = cycle(rate=_free * ai * ho * no / kh,
                          per_cycle=[move(1, ai, ao), move(1, ho, hi), move(1, no, ni)], publish_extent=True)
        his_exit = cycle(rate=_free * ao * hi * ni / kh,
                         per_cycle=[move(1, ao, ai), move(1, hi, ho), move(1, ni, no)], publish_extent=True)
        export = cycle(rate=_scale * ai * lo * no,
                       per_cycle=[move(1, ai, ao), move(1, lo, li), move(1, no, ni)], publish_extent=True)
        reverse = cycle(rate=_scale * ao * li * ni,
                        per_cycle=[move(1, ao, ai), move(1, li, lo), move(1, ni, no)], publish_extent=True)

    return YLatExchange


YLatExchange = exchange_type(2.01 * U)


carrier = cell.stock(cytosol, "surface_slc7a6_4f2hc", U)
route = YLatExchange(carrier=carrier, ai=arginine, ao=bath, li=leucine,
                     lo=outside_leu, ni=sodium_in, no=sodium_out, hi=his, ho=hist_out,
                     ki=lys_c, ko=lys_out, oi=ornithine, oo=orn_outside,
                     ali=alanine, alo=outside_ala)
supply = synthesis(carrier, 0 * U / T, source="Optional assembled surface pulse.")
loss = degradation(carrier, 0.1 / T, source="Match CAT1 illustrative lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
# At fixed cytosolic arginine compare ARG1 use and leucine-dependent
# translation. Total cationic amino acid loss equals sodium gain.
start: dict[Stock, Quantity] = {carrier: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=carrier).named("bl_l08_ylat2_carrier_access"),
)
