"""Q2TBA0 KLHL40. Its supported client is LMOD3, and holding it is what
keeps the nucleator alive: a bound LMOD3 is shielded from the loss its
own module applies, at the cost of not nucleating while held.

The client, and the step. The record's function lead states that KLHL40
promotes stabilization of LMOD3 by acting as a negative regulator of
LMOD3 ubiquitination; PMID 23746549 is the entry's reference for the
pair and was not read here. l01_lmod3 supplies available_LMOD3 as a
conditional skeletal pulse, reads it as the nucleator that seeds three
ACTA1 per event, and retires it at an assumed 20 T. This file adds the
one thing the record supports: KLHL40 takes LMOD3 into a complex and
that complex is not in the pool the loss acts on.

How lifetime and availability trade off. The binding is reversible, so
the complex is a reservoir rather than a sink: LMOD3 cycles in and out,
and at balance a larger KLHL40 pulse leaves more total LMOD3 in the cell
and a smaller free fraction. Nucleation reads the free pool, so the
effect on seeded filaments is not monotonic in KLHL40, and that is the
comparison to run rather than a prediction. Nothing here asserts that
the held LMOD3 nucleates; if the stabilized form is shown to work while
bound, a second seeding term belongs beside the first one in l01_lmod3,
which owns that reaction.

What is not written. The record tags KLHL40 as a CRL3 adaptor (IBA,
GO:0031463) while the same lead has it opposing ubiquitination of its
client, and how an adaptor protects rather than delivers is unresolved,
so no ligase reaction, no donor package and no proteasome step appear
here: only the protection. The sarcomeric A-band and I-band localization
of the entry is not represented either, this cell having no band states.
Implemented here, not run.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend,
)
from runs.contributions.l01_lmod3 import factor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ClientProtection(Component):
    source = (
        "Direction only from the record: KLHL40 stabilizes LMOD3. No "
        "affinity, occupancy or exchange rate is given. Borrowed: 1/(U T) "
        "association at unit partners and a 2 T residence, the reversible "
        "1:1 scales this cell uses throughout, so protection and the 20 T "
        "loss of l01_lmod3 are comparable at unit inputs and neither wins "
        "by construction. Assumed: one client per adaptor, the complex "
        "excluded from the client's loss, and the adaptor returned intact "
        "on release, so one KLHL40 can shield many LMOD3 over time."
    )
    adaptor: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    hold = cycle(rate=on * adaptor * client,
                 per_cycle=[move(1, adaptor, held), spend(1, client)], publish_extent=True)
    let_go = cycle(rate=off * held, per_cycle=[move(1, held, adaptor), form(1, client)])


adaptor = cell.stock(cytosol, "available_klhl40", U)
held = cell.stock(cytosol, "klhl40_lmod3", U)
parts: tuple[Component, ...] = (
    ClientProtection(adaptor=adaptor, client=factor, held=held).named("l01b_klhl40_holds_lmod3"),
    Access(pool=adaptor).named("l01b_available_klhl40_access"),
    synthesis(adaptor, 0 * U / T,
              source="Conditional skeletal muscle KLHL40 pulse, as for its client in "
                     "l01_lmod3. No copy number or half-life for KLHL40 in the hepatocyte "
                     "tables: unknown, not zero."),
    degradation(adaptor, 0.05 / T,
                source="Borrow the 20 T persistence l01_lmod3 assumes for its client, so "
                       "neither partner outlives the other by assumption. A KLHL40 holding "
                       "a client is protected here too."),
)
# Compare free and held LMOD3, total LMOD3, seeded ACTA1 and the
# phosphates it releases across KLHL40 pulses at a matched LMOD3 input.
# Each held state holds one KLHL40 and one LMOD3, counted once in each.
start: dict[Stock, Quantity] = {adaptor: 0 * U, held: 0 * U}
