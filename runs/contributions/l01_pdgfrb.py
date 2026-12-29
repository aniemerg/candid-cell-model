"""Competition for secreted PDGF-BB links PDGFRA to active PLCG1.

Compare alpha-receptor recruitment and IP3 supply across beta-receptor
pulses. Each activated dimer retains one BB and two receptor chains
including during PLCG1 engagement. Count one ATP per representative
Y1021 mark and one per downstream transfer. Exclude heterodimers and
other autophosphorylation sites from this early signaling cohort.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_pdgfa import routes
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_flt1 import free, product
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class BetaReceptor(Component):
    source = (
        "P09619 RHEA:10596, PMID 8443409 human receptor expressed in "
        "epithelial cells supports Y1021-dependent PLCG1 recruitment. "
        "Borrow BB capture from l06_pdgfbb and single-site priming and "
        "transfer scales from l12_flt1. Assume 2/T ligand, receptor and "
        "complex access limits and negligible dimer loss before signaling."
    )
    ligand: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    chains = share(receptor, capacity=ceiling * receptor, grant=proportional)
    dimers = share(ligand, capacity=ceiling * ligand, grant=proportional)
    access = share(bound, capacity=ceiling * bound, grant=proportional)
    capture = parameter(0.5 / (U * U * T), nonnegative=True)
    priming = parameter(1 / (U * T), nonnegative=True)
    recruit = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    pair = cycle(rate=capture * ligand * receptor * receptor,
                 per_cycle=[spend(1, ligand), spend(2, receptor), form(1, dimer)], publish_extent=True)
    prime = cycle(rate=priming * dimer * atp,
                  per_cycle=[move(1, dimer, marked), move(1, atp, adp)])
    bind = cycle(rate=recruit * marked * enzyme,
                 per_cycle=[spend(1, enzyme), move(1, marked, bound)])
    leave = cycle(rate=off * bound, per_cycle=[form(1, enzyme), move(1, bound, marked)])
    modify = cycle(rate=transfer * bound * atp,
                   per_cycle=[move(1, bound, marked), move(1, atp, adp), form(1, released)],
                   publish_extent=True)


receptor, dimer, marked, bound = (
    cell.stock(cytosol, name, U) for name in (
        "surface_pdgfrb_monomers", "pdgfbb_pdgfrb_dimer", "pdgfrb_py1021", "pdgfrb_plcg1",
    )
)
route = BetaReceptor(ligand=routes["bb"][-1], receptor=receptor, dimer=dimer, marked=marked,
                     enzyme=free, bound=bound, released=product, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(receptor, 0 * U / T, source="Optional beta receptor surface pulse."),
    degradation(receptor, 0.05 / T, source="Assume 20 T free receptor residence."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (receptor, dimer, marked, bound)}
