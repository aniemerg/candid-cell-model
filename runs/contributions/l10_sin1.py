"""Q9BPZ7. Compare AKT1 priming and INPP5K access at fixed
PI3K and variable RICTOR input. Count one PIP3 and one SIN1-containing
mTORC2 unit per kinase-bound state. Count another PIP3 and an
unmarked AKT1 per client-bound state. This moves kinase out of all soluble
routes while bound. One ATP per AKT1 Ser473 phosphorylation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_ins_eif4b import mtorc2, inactive, primed, pip3, atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_pdgfra import EffectorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AktContact(EffectorBinding):
    source = (
        "R-HSA-9860833 and PMID 12176338 human AKT PH domain. "
        "Use a 1:1 lipid contact at the cytosolic membrane face. "
        "Borrow PHLDA3 1/(U T) association and 0.5/T release. "
        "Select only PIP3 in this cohort. Free AKT1 still samples "
        "transient contacts in the soluble kinase branch. Compare "
        "PHLDA3 binding at fixed total lipid as AKT1 varies."
    )


class Sin1Engagement(Component):
    source = (
        "PMC4631654 mammalian SIN1 PH domain PIP3 interaction and "
        "relief of kinase inhibition. Choose this inducible fraction "
        "without asserting obligatory PIP3 for all mTORC2. Assume "
        "1/(U T) association and 0.5/T release. Assume immediate "
        "AKT1 release from its own PIP3 after Ser473 transfer. "
        "Assume a twofold increase over its dilute priming coefficient "
        "and a short membrane residence excluding MLST8 exchange."
    )
    kinase: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(2 / (U * U * T), nonnegative=True)
    dock = cycle(rate=binding * kinase * lipid,
                 per_cycle=[move(1, kinase, bound), spend(1, lipid)])
    leave = cycle(rate=release * bound, per_cycle=[move(1, bound, kinase), form(1, lipid)])
    prime = cycle(rate=activity * bound * substrate * atp,
                  per_cycle=[move(1, substrate, product), form(1, lipid), move(1, atp, adp)],
                  publish_extent=True)


bound = cell.stock(cytosol, "surface_mtorc2_sin1_pip3", U)
client = cell.stock(cytosol, "surface_akt1_pip3", U)
parts: tuple[Component, ...] = (
    AktContact(site=pip3, free=inactive, bound=client),
    Access(pool=client).named("akt1_pip3_access"),
    Sin1Engagement(kinase=mtorc2, lipid=pip3, bound=bound, substrate=client,
                   product=primed, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {bound: 0 * U, client: 0 * U}
