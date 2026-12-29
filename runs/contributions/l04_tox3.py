"""Reporter coupling from the shared calcium pulse to CBP availability.

O15405 GO:0003713. Neuronal reporter and interaction data (PMID
19196971) motivate a CREB-associated TOX3 and CBP requirement for
calcium-dependent FOS expression. Assume transfer to a permissive human
promoter. Treat exchangeable calcium as an upstream signal, with rapid
nuclear communication. The pool is in abstract U, not a concentration.
No simultaneous tissue identity is implied.

Each occupied site holds one TOX3 and one CBP equivalent, temporarily
excluding free CBP uses. CREB is implicit on the supplied sites. At unit
calcium use half-maximal recruitment, with a maximum 1/T per site at
unit protein supplies. Assume 1 T residence. All scales hypothetical.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.acetylation import crebbp
from runs.contributions import l01_cardiac as pulse, l04_mnt as mnt, transcription as tx
from runs.nuclear_inventory import cell, nucleus


class CalciumResponse(Component):
    source = "O15405. Lump CREB activation and coactivator recruitment."
    calcium: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    cbp: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    recruit = cycle(
        rate=binding * factor * cbp * vacant * calcium / (calcium + 1 * U),
        per_cycle=[spend(1, factor), spend(1, cbp), spend(1, vacant), form(1, active)],
    )
    reset = cycle(
        rate=release * active,
        per_cycle=[spend(1, active), form(1, factor), form(1, cbp), form(1, vacant)],
    )


class FOSOutput(mnt.MNTTemplate):
    source = "PMID 19196971. Only the calcium-dependent FOS component is counted."


tox3 = cell.stock(nucleus, "available_tox3", U)
vacant = cell.stock(nucleus, "fos_creb_sites", U)
active = cell.stock(nucleus, "fos_creb_tox3_cbp", U)
rna = cell.stock(nucleus, "fos_calcium_induced_rna", U)
parts: tuple[Component, ...] = (
    CalciumResponse(calcium=pulse.calcium, factor=tox3, cbp=crebbp, vacant=vacant, active=active),
    FOSOutput(
        productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
        available=active, message=rna,
    ),
)
# Match available CBP initially. Reserve 0.1% of other locus weight.
start: dict[Stock, Quantity] = {tox3: 1 * U, vacant: 0.001 * U, active: 0 * U, rna: 0 * U}
