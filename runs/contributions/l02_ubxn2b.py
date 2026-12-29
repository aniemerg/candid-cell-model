"""PMID 23649807. Joint p37/p47 depletion increased centrosomal
Aurora A in human cells. Direct extraction inferred from worm work.
Use a prophase pulse of accessible centrosomal kinase. Represent
net mobilization with alternative p37 or p47 adaptor equivalents,
without requiring an adaptor heterodimer or proteolysis. Assume
equal contribution since individual efficiencies are unresolved.

Compare TPX2 access and PP1 release from SPI at fixed motor and
centrosomal input. Count one Aurora A in either localized or mobile
state, and one VCP hexamer per occupied adaptor equivalent.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_fbxl7 import client
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_vcp import motor
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AuroraMobilization(Component):
    source = (
        "Assume rapid UFD1 exchange as for l09_pp1 and 1 T adaptor "
        "residence. One pooled ATP debit per release at 1 U/T for "
        "unit inputs. Exact motor step count unresolved."
    )
    adaptor: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / (U * U * T), nonnegative=True)
    recruit = cycle(rate=capture * adaptor * motor,
                    per_cycle=[move(1, adaptor, bound), spend(1, motor)])
    release = cycle(rate=off * bound, per_cycle=[move(1, bound, adaptor), form(1, motor)])
    mobilize = cycle(rate=turnover * bound * local * atp,
                     per_cycle=[move(1, local, mobile), move(1, atp, adp), form(1, phosphate)],
                     publish_extent=True)


local = cell.stock(cytosol, "prophase_centrosomal_aurka", U)
p37, p47, bound37, bound47 = states = tuple(cell.stock(cytosol, name, U) for name in (
    "mitotic_ubxn2b", "mitotic_nsfl1c", "vcp_ubxn2b", "vcp_nsfl1c",
))
parts: tuple[Component, ...] = (
    Access(pool=local).named("aurka_centrosomal_access"),
    *(part for name, adaptor, bound in (("p37", p37, bound37), ("p47", p47, bound47)) for part in (
        Access(pool=adaptor).named(name + "_mitotic_access"),
        AuroraMobilization(adaptor=adaptor, motor=motor, bound=bound, local=local, mobile=client,
                           atp=atp_c, adp=adp_c, phosphate=phosphate_c).named(name + "_aurka"),
        synthesis(adaptor, 0 * U / T, source="Conditional prophase adaptor availability."),
        degradation(adaptor, 0.05 / T, source="Assume 20 T free lifetime over a short pulse."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (local, *states)}
