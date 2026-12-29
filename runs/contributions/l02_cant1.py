"""Couple glycan donor recycling to the trans-Golgi calcium pool.

Q8WVQ1 RHEA:36799, PMIDs 12234496 and 15248776. Follow luminal
UDP, GDP and weak ADP hydrolysis. Products can drive SLC35D4 and SLC35C1
exchange, respectively. Treat calcium as a rapidly equilibrating
activator present in excess over sites. Use a competent enzyme pool
with assembly implicit and no contribution from secreted CANT1.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share,
)
from runs.contributions.l01_entpd6 import phosphate
from runs.contributions.l02_fut8 import counter as gmp, gdp
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.contributions.l11_bpnt2 import amp
from runs.contributions.l11_fam20c import adp
from runs.contributions.l11_nckx5 import ca
from runs.contributions.l11_slc35a5 import counter as ump
from runs.protein_turnover import degradation, synthesis


class NucleotideRecovery(Component):
    source = (
        "Assume competition at a common active site, equal 1 U UDP and GDP "
        "half scales, 1 U half activation by calcium and twice the "
        "turnover on UDP vs GDP to represent preference qualitatively. "
        "Use ENTPD6 order of magnitude at unit enzyme. Buffer water."
    )
    active: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    ump: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    gmp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    # Q8WVQ1, PMID 16835225. Transfer only low native ADP activity
    # to the luminal enzyme. Assume tenfold weaker competition and
    # tenfold slower turnover than UDP (1% dilute efficiency).
    weight_a = parameter(0.1, nonnegative=True)
    relative_a = parameter(0.1, nonnegative=True)
    pi: Stock = reads_amount(U)
    half_ca = parameter(1 * U, within=(0.001, 1000))
    half = parameter(1 * U, within=(0.001, 1000))
    turnover = parameter(2 / T, nonnegative=True)
    relative = parameter(0.5, nonnegative=True)
    limit = parameter(3 / T, nonnegative=True)
    access = share(udp, capacity=limit * udp, grant=proportional)
    _rate = turnover * active * calcium / (half_ca + calcium) / (half + udp + gdp + weight_a * adp)
    recycle_a = cycle(rate=relative_a * _rate * weight_a * adp,
                      per_cycle=[move(1, adp, amp), form(1, pi)], publish_extent=True)
    recycle_u = cycle(rate=_rate * udp,
                      per_cycle=[move(1, udp, ump), form(1, pi)], publish_extent=True)
    recycle_g = cycle(rate=relative * _rate * gdp,
                      per_cycle=[move(1, gdp, gmp), form(1, pi)], publish_extent=True)


active = golgi_stock("active_cant1")
route = NucleotideRecovery(active=active, calcium=ca, udp=udp, ump=ump, gdp=gdp, gmp=gmp,
                           adp=adp, amp=amp, pi=phosphate)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.05 * U / T, source="Assume steady Golgi maturation at 1 U."),
    degradation(active, 0.05 / T, source="Match ENTPD6 20 T mean lifetime."),
)
# Compare UMP recovery at matched UDP as FAM20B generates ADP.
# Each ADP contributes one AMP to the BPNT2 pool and one free Pi,
# with transferred phosphate still on the linker.
# Seed calcium and limiting GMP with positive G0 and GDP-fucose. Vary
# CANT1 supply and compare G0F and UDP-GlcNAc import. Each hydrolysis
# retains the nucleoside and releases one phosphate in the Golgi.
start: dict[Stock, Quantity] = {active: 1 * U}
