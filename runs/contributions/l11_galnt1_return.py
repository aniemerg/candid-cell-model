"""Retrieve GALNT1 by Rab6A and restore activity after COPII return.

At equal starting Golgi enzyme compare O-GalNAc initiation and p24
cargo competition across Rab6A pulses. Sum GALNT1 across all stages,
including COPII transit. Only the outbound retrograde carrier retains
one GTP-Rab6A and one BICD2-dynein-dynactin set.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l01_galnt1 import galnt1
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_copii import Budding, free
from runs.contributions.l11_dynactin import active
from runs.contributions.l11_ric1 import mobile, delivered
from runs.contributions.l12_rab6_er import RetrogradeCarrier
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TransferaseAccess(Component):
    source = (
        "R-HSA-8849348 GALNT1 cargo, R-HSA-8849320 ER form. Assume "
        "one enzyme per carrier, inactive for Golgi substrates until "
        "re-export. Use Rab6A-BICD2 branch at 0.5/T unit recognition "
        "and COPII recovery. Allow 2/T for retrieval plus existing "
        "Golgi loss. Hepatocyte 32.183/33.405 h half-lives (PMID "
        "29449567) lack form and T mapping. No additional loss."
    )
    enzyme: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(enzyme, capacity=limit * enzyme, grant=proportional)


carrier, arrived, er, loaded, outbound = (
    cell.stock(cytosol, stage + "_galnt1", U) for stage in (
        "rab6a_bicd2", "er_arrived", "er", "copii_loaded", "golgi_bound",
    )
)
parts: tuple[Component, ...] = (
    TransferaseAccess(enzyme=galnt1),
    RetrogradeCarrier(source_cargo=galnt1, marker=mobile, motor=active, carrier=carrier,
                      track=polymer, arrived=arrived, released=delivered, destination=er,
                      atp=atp_c, adp=adp_c, pi=phosphate_c,
                      recognition=0.5 / (U * U * T)).named("galnt1_retrieval"),
    Budding(cargo=er, capacity=free, loaded=loaded, outbound=outbound, arrived=galnt1).named("galnt1_export"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (carrier, arrived, er, loaded, outbound)}
