"""Complete the ER route to Glc3Man9GlcNAc2-PP-Dol.

Q9Y673 RHEA:15401 PMID 10359825, ALG5 makes Dol-P-Glc at the
cytosolic face. Net inward donor delivery is effective, transporter
unassigned. Do not equate this flux with Man5-PP-Dol translocation.
doi:10.1038/s41467-024-48999-3 supports RFT1-dependent Man5 passage.
ALG3 adds mannose six. Existing ALG9/12 supply Man9. UniProt Q9Y672
and the same pathway support ALG6, ALG8 and ALG10 in sequence.
Each mature donor retains the initial PP-Dol and returns three Dol-P
from glucose donors. Keep PP-Dol returned by OST separate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, proportional, reads_amount, share
from runs.contributions.l02_alg11 import m5
from runs.contributions.l02_alg9 import man6, man9, mpdu1
from runs.contributions.l02_dolichol import dol_p
from runs.contributions.l02_glycan import udp
from runs.contributions.l02_ost import donor as mature
from runs.contributions.l10_glycogen import udp_glucose
from runs.contributions.l12_pigb import donor as dol_man
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LloTransport(Component):
    source = (
        "R-HSA-446212, PMC5127727 bidirectional ATP-independent "
        "glycolipid flipping, doi:10.1038/s41467-024-48999-3 "
        "reconstituted RFT1. Select its contribution with equal "
        "effective leaflet capacities and symmetric 1/(U T) exchange. "
        "At equal Man5 pools gross fluxes cancel. ALG3 consumption "
        "maintains net inward transfer. Count Man5 across leaflets. "
        "Hold Dol-P-Glc transport at a separate 1 T effective wait."
    )
    enzyme: Stock = reads_amount(U)
    flippase: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    m5: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    synthesis_rate = parameter(1 / (U * U * T), nonnegative=True)
    transport = parameter(1 / T, nonnegative=True)
    flip = parameter(1 / (U * T), nonnegative=True)
    limit = parameter(3 / T, nonnegative=True)
    acceptor_access = share(acceptor, capacity=limit * acceptor, grant=proportional)
    donors = share(inside, capacity=limit * inside, grant=proportional)
    charge = cycle(rate=synthesis_rate * enzyme * carrier * sugar,
                   per_cycle=[move(1, carrier, loaded), move(1, sugar, spent)], publish_extent=True)
    enter = flow(source=loaded, target=inside, rate=transport * loaded, publish_total=True)
    return_m5 = flow(source=acceptor, target=m5, rate=flip * flippase * acceptor, publish_total=True)
    deliver = flow(source=m5, target=acceptor, rate=flip * flippase * m5, publish_total=True)


class LuminalDonorUse(Component):
    source = (
        "R-HSA-446188. PMID 11179430, mammalian Lec35 studies, "
        "supports MPDU1-dependent utilization of both Dol-P-Man "
        "and Dol-P-Glc. Model availability at transfer without "
        "assigning flippase activity. Assume half response at 1 U "
        "MPDU1 and 2/(U² T) maximal coefficient, preserving the "
        "previous unit-input rate. ALG9 uses the same response. "
        "Other consumer modules retain implicit reference availability."
    )
    active: Stock = reads_amount(U)
    regulator: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    target_site: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    turnover = parameter(2 / (U * U * T), nonnegative=True)
    transfer = cycle(
        rate=turnover * active * donor * target_site * regulator / (half + regulator),
        per_cycle=[move(1, donor, carrier), move(1, target_site, product)], publish_extent=True,
    )


rft1, alg3, alg5, alg6, alg8, alg10 = enzymes = tuple(
    cell.stock(cytosol, "er_active_" + name, U)
    for name in ("rft1", "alg3", "alg5", "alg6", "alg8", "alg10")
)
inner5, loaded, inside, first, second = lipids = tuple(
    cell.stock(cytosol, "er_" + name, U)
    for name in ("luminal_man5_pp_dol", "outer_dol_p_glc", "luminal_dol_p_glc",
                 "glc_man9_glcnac2_pp_dol", "glc2_man9_glcnac2_pp_dol")
)
parts: tuple[Component, ...] = (
    LloTransport(enzyme=alg5, flippase=rft1, carrier=dol_p, sugar=udp_glucose, spent=udp,
                 loaded=loaded, inside=inside, m5=m5, acceptor=inner5),
    LuminalDonorUse(regulator=mpdu1, active=alg3, donor=dol_man, carrier=dol_p,
                    target_site=inner5, product=man6).named("alg3_man6"),
    *(LuminalDonorUse(regulator=mpdu1, active=enzyme, donor=inside, carrier=dol_p,
                 target_site=before, product=after).named(name)
      for name, enzyme, before, after in (
          ("alg6_first", alg6, man9, first),
          ("alg8_second", alg8, first, second),
          ("alg10_third", alg10, second, mature),
      )),
    *(part for enzyme in enzymes for part in (
        synthesis(enzyme, 0.1 * U / T, source="Match ALG12 balanced supply at 1 U."),
        degradation(enzyme, 0.1 / T, source="Borrow ALG12 10 T lifetime, no hours conversion."),
    )),
)
start: dict[Stock, Quantity] = {
    **{s: 1 * U for s in enzymes}, **{s: 0 * U for s in lipids},
}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_alg5 = measured_lifetime("ALG5", alg5)
parts = life_alg5.renew(parts)
start.update(life_alg5.start)
