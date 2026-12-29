"""Costameric keratin capture beside cortical actin anchoring.

P08727. PMID 16000376 reports dystrophin actin-binding domain
association with K8/K19 filaments in COS-7 cells and costameric
localization in striated muscle. Model alternative capture at the
same laminin-211/DAG1 cohort. Assume one accessible footprint per
two K8/K19 dimers after incorporation into an implicit filament.
No transfer of hepatocyte half-lives to muscle.

Vary K19 at fixed K8 and compare dystrophin availability for the
actin route and nidogen docking. Count two K8 and two K19 in each
vacant or engaged footprint. Engaged also holds one dystrophin,
DAG1 pair and laminin. No actin taken up by the keratin contact.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_krt75 import FollicularAssembly
from runs.contributions.l12_dystrophin import linker, docked
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CostamereAssembly(FollicularAssembly):
    source = (
        "Borrow K75 1 T dimer formation at unit partners and 0.5/(U T) "
        "incorporation. Retain muscle footprints outside the epithelial pool."
    )


class KeratinAnchor(Component):
    source = (
        "Assume a limited keratin footprint with the same unit capture "
        "and 10 T residence as the actin comparison. Count only this "
        "attachment during residence, without assigning molecular affinity."
    )
    site: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    protein: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    bind = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.1 / T, nonnegative=True)
    tether = cycle(rate=bind * site * surface * protein,
                   per_cycle=[move(1, surface, anchored), spend(1, site), spend(1, protein)])
    release = cycle(rate=off * anchored,
                    per_cycle=[move(1, anchored, surface), form(1, site), form(1, protein)])


k8, k19, dimer, site, held = states = tuple(cell.stock(cytosol, name, U) for name in (
    "muscle_krt8", "muscle_krt19", "muscle_k8_k19_dimer", "costamere_k8_k19", "k8_k19_dmd_dag1_lm211",
))
parts: tuple[Component, ...] = (
    CostamereAssembly(type_i=k19, type_ii=k8, dimers=dimer, contacts=site),
    KeratinAnchor(site=site, surface=docked, protein=linker, anchored=held),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
