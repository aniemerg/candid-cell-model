"""R-HSA-975903 Q9UM21 and Q9UQ53. GnT-IV adds a beta1,4 GlcNAc to the alpha1,3 arm.

PMID 17006639, recombinant human GnT-IVa/b expressed in COS7. Select
the biantennary G0 cohort followed by FUT8. Compare the first
modification only. Stop at a triantennary glycan without inferring
resistance to future core fucosylation. Retain distinct glycan backbones.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l02_fut8 import g0
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.contributions.l11_slc35a5 import lumen
from runs.protein_turnover import degradation, synthesis


class G0Access(Component):
    source = "Share two G0 pools/T among FUT8 and both GnT-IV isozymes."
    substrate: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(substrate, capacity=limit * substrate, grant=proportional)


class GnTIVb(Component):
    source = (
        "Apparent Km 0.242 mM UDP-GlcNAc and 10.5 mM glycan acceptor. "
        "Borrow the latter for accessible G0 and assume 1 mM/U for "
        "both as in l02_dag1_m2. Use independent saturation, 1/T "
        "maximum turnover and up to two site pools per T."
    )
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    kd = parameter(0.242 * U, within=(0.001, 1000))
    ks = parameter(10.5 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    extend = cycle(
        rate=turnover * active * donor / (kd + donor) * substrate / (ks + substrate),
        per_cycle=[move(1, donor, released), move(1, substrate, product)],
        publish_extent=True,
    )


class GnTIVa(GnTIVb):
    source = (
        "PMID 17006639 COS7-expressed human enzymes. IVb Km for "
        "UDP-GlcNAc was twice IVa and PA-glycan Km was three to "
        "six times IVa. Use fourfold for accessible G0 as an estimate. "
        "Borrow 1 mM/U and equal 1/T limiting turnover from IVb."
    )


iva = golgi_stock("active_mgat4a")
active = golgi_stock("active_mgat4b")
branched = golgi_stock("g0_triantennary_gntiv")
parts: tuple[Component, ...] = (
    G0Access(substrate=g0),
    GnTIVa(active=iva, donor=lumen, substrate=g0, product=branched, released=udp,
           kd=0.121 * U, ks=2.625 * U),
    synthesis(iva, 0 * U / T, source="Optional tissue-dependent additional GnT-IVa."),
    degradation(iva, 0.05 / T, source="Borrow 20 T IVb lifetime."),
    GnTIVb(active=active, donor=lumen, substrate=g0, product=branched, released=udp),
    synthesis(active, 0.05 * U / T, source="Match FUT8 assumed 1 U supply."),
    degradation(active, 0.05 / T, source="Borrow FUT8 20 T lifetime."),
)
start: dict[Stock, Quantity] = {iva: 0 * U, active: 1 * U, branched: 0 * U}
