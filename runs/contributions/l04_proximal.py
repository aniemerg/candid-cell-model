"""R-HSA-9970431. Resolve proximal CPA retention on minor messages.

Use CPSF for basal cleavage without extra CFIm as before. R-HSA-9970191 and PMIDs 35177537 and 35177536
support RBBP6 activation and ATP binding by CLP1 before cleavage.
Assume one CF II and RBBP6 retained through release, with PAPOLA
joining at priming. ATP binding is rapid, nonhydrolytic and half
saturated at an assumed 1 U. One PABPN1 complement accompanies the
extended tail. Buffer PP1 and core deubiquitination. Release to TREX-2
only after processing. Count CPSF on every intermediate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_cpsf6 as processing, l04_cfiim as cf, l04_fos_cpsf3 as fos
from runs.contributions import l04_minor_activation as minor, l04_wmm as wmm, l04_paxt as paxt
from runs.contributions import l05_dtd1 as products, l10_exchange as energy
from runs.nuclear_inventory import cell, nucleus


class ProximalProcessing(Component):
    source = (
        "Keep 1 T cleavage at "
        "0.1 U CF II and other partners at 1 U. Borrow the 10 + 240 "
        "tail and 1 T release delay from FOS. ATP debited per residue."
    )
    substrate: Stock = reads_amount(U)
    cpsf: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    cut: Stock = reads_amount(U)
    primer: Stock = reads_amount(U)
    tailed: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    cfii: Stock = reads_amount(U)
    pap: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    binder: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    basal = parameter(20 / (U * U * U * T), nonnegative=True)
    initiation = parameter(1 / (U * U * T), nonnegative=True)
    extension = parameter(1 / (U * U * T), nonnegative=True)
    recycling = parameter(1 / T, nonnegative=True)
    cleave = cycle(rate=basal * substrate * cpsf * cfii * factor * atp / (atp + 1 * U),
                   per_cycle=[move(1, substrate, cut), spend(1, cpsf), spend(1, cfii),
                              spend(1, factor), form(1, fragment)], publish_extent=True)
    prime = cycle(
        rate=initiation * cut * pap * atp,
        per_cycle=[move(1, cut, primer), spend(1, pap),
                   spend(10, atp), form(10, ppi)],
    )
    extend = cycle(rate=extension * binder * primer * atp,
                   per_cycle=[move(1, primer, tailed), spend(1, binder), spend(240, atp), form(240, ppi)])
    release = cycle(
        rate=recycling * tailed,
        per_cycle=[move(1, tailed, ready), form(1, cpsf), form(1, cfii), form(1, pap),
                   form(1, factor), form(1, binder)], publish_extent=True,
    )


parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {}
for name, substrate, ready in (("plain", minor.joined, processing.plain_ready),
                               ("marked", wmm.tagged, processing.marked_ready)):
    cut, primer, tailed = (
        cell.stock(nucleus, name + "_proximal_cpsf_" + state, U) for state in ("cut", "a10", "a250")
    )
    parts += (ProximalProcessing(
        substrate=substrate, cpsf=processing.complete, fragment=processing.proximal, cut=cut,
        primer=primer, tailed=tailed, ready=ready, cfii=cf.dimer, pap=processing.papola,
        factor=fos.rbbp6, binder=paxt.pabpn1, atp=energy.atp_c, ppi=products.ppi,
    ).named(name + "_proximal_processing"),)
    start.update({cut: 0 * U, primer: 0 * U, tailed: 0 * U})
