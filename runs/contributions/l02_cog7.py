"""P83436, PMID 15107842. Resolve COG lobe B before enzyme retrieval.

PMC4226102 supports conserved COG5:COG7 contact and glycosylation
dependence. Require one each of COG6 and COG8 as a matched input
before joining the existing lobe A. PMC9969905 and PMC12260175
motivate a retrograde glycosyltransferase carrier. Select one active
B4GALT1 equivalent per tracer carrier. COG7 effects are mediated by
the octamer, with no direct cargo recognition assigned.

Replace preassembled COG and Golgi B4GALT1 input with subunits
and tracer. Vary COG7 at matched terminal GlcNAc and UDP-Gal.
Compare Golgi SNARE usage and LacNAc secretion. Include COG7 in
pair, lobe B and all octamer states, enzyme in mobile and tethered
carriers until fusion, and one cis SNARE set per fusion.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l02_cog3 import second
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_b4galt1 import free
from runs.contributions.l11_cog import CogCapture, cog, ready, cis, delivered
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CogSevenAssembly(Component):
    source = "Borrow lobe A unit encounter rate and stable assembly after partner recruitment."
    pair: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    rate = parameter(1 / (U*T), nonnegative=True)
    finish = cycle(rate=rate * pair * partners, per_cycle=[move(1, pair, complete), spend(1, partners)])


class GalTransferaseFusion(Component):
    source = "Match l11_cog fusion at 2/(U T). Assume immediate access to luminal acceptor."
    held: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    pairing = parameter(2 / (U*T), nonnegative=True)
    fuse = cycle(rate=pairing * held * ready,
                 per_cycle=[move(1, held, delivered), move(1, ready, cis), form(1, sites),
                            form(1, enzyme)], publish_extent=True)


five, seven, pair, partners, mobile, held = states = tuple(cell.stock(cytosol, name, U) for name in (
    "golgi_free_cog5", "golgi_free_cog7", "golgi_cog5_cog7", "golgi_cog6_8_sets",
    "retrograde_b4galt1_carriers", "cog_bound_b4galt1_carriers",
))
parts: tuple[Component, ...] = (
    SkaPairing(first=five, second=seven, pair=pair).named("cog5_cog7_contact"),
    CogSevenAssembly(pair=pair, partners=partners, complete=second),
    CogCapture(mobile=mobile, sites=cog, held=held).named("cog_b4galt1_capture"),
    GalTransferaseFusion(held=held, sites=cog, ready=ready, cis=cis, delivered=delivered, enzyme=free),
    Access(pool=seven).named("cog7_free_access"),
    Access(pool=pair).named("cog5_cog7_access"),
    synthesis(seven, 0 * U/T, source="Optional cytosolic COG7 input."),
    degradation(seven, 0.05/T, source="Borrow free COG3 20 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
