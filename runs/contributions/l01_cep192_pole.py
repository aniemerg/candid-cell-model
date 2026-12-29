"""PMID 17980596 and Joukov et al., Mol Cell 2014,
S1097276514005243. CEP192 scaffolds the mitotic Aurora A–Polo
cascade and recruits gamma-tubulin complexes. Begin after kinase
activation with shared active PLK1. Compare FBXL13 tagging and
spindle polymer across core PCNT inputs at fixed CEP192.

Count one PCNT and one CEP192 per occupied state, one phosphate
after licensing and fourteen gamma equivalents per loaded template.
Only soluble alpha/beta dimers supply new polymer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l01_gravin import free, atp_c, adp_c
from runs.contributions.l01_pcnt_cep131 import site
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l05_brsk1 import gamma, capture, soluble, polymer
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_cep295 import pcm
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PoleScaffold(SkaPairing):
    source = (
        "Use one accessible pericentrin position per recruited set. "
        "Assume initial 1/(U T) encounter, 2 T residence and stable "
        "retention after licensing. Other PCM partners are permissive."
    )


class MitoticPoleTemplate(Component):
    source = (
        "Resolve one limiting PLK1 transfer with other marks already "
        "present. Match gravin transfer at 1 T unit inputs. Assume "
        "one gamma ring per licensed site and rapid scaffold reuse "
        "after ring departure. Borrow AKAP450 recruitment, 2 T ring "
        "residence and common polymer capture. Buffer tubulin nucleotide."
    )
    kinase: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    licensed: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    license = cycle(rate=activity * kinase * docked * atp,
                    per_cycle=[move(1, docked, licensed), move(1, atp, adp)])
    recruit = cycle(rate=binding * licensed * available / 14,
                    per_cycle=[move(1, licensed, occupied), spend(14, available)], publish_extent=True)
    leave = cycle(rate=off * occupied, per_cycle=[move(1, occupied, licensed), form(14, available)])
    grow = flow(source=dimer, target=lattice, rate=capture.gain * 14 * occupied * dimer, publish_total=True)


pair, marked, loaded = states = tuple(cell.stock(cytosol, name, U) for name in (
    "pcnt_cep192", "pcnt_plk1_marked_cep192", "pcnt_marked_cep192_gamma_ring",
))
parts: tuple[Component, ...] = (
    PoleScaffold(first=site, second=pcm, pair=pair),
    Access(pool=pair).named("pcnt_cep192_access"),
    MitoticPoleTemplate(kinase=free, docked=pair, licensed=marked, available=gamma,
                        occupied=loaded, dimer=soluble, lattice=polymer, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
