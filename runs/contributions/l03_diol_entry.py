"""RE-193537. The non-12-hydroxylated diol crosses into the matrix too.

Reactome R-HSA-193537, in bile acid synthesis via 7alpha-hydroxycholesterol,
translocates 5beta-cholestan-3alpha,7alpha-diol from the cytosol to the
mitochondrial matrix, citing PMID 12543708; the event was read from the
queue record and the paper was not.

l06_akr1d1 makes that diol in the cytosol on the AKR1C4 branch that
leads to chenodeoxycholate, and l06_dhca_supply oxidizes its side chain
in the matrix with the CYP27A1 sites of l06_cyp27a1, sharing those
sites with the THCA route. That module read the cytosolic pool
directly, while l06_terminal_sterol and l03_triol_entry make the same
crossing explicit for the other three sterols of this pathway.

Here the crossing is explicit for the last of them, with the same law
and rate, and the DHCA side-chain oxidation reads the matrix pool.

Another component sees the two compartments move oppositely: sterol
that enters leaves the cytosolic diol pool, which the ring reductions of
l06_akr1d1 share with their other substrates, so a slow crossing holds
the diol in the cytosol while matrix DHCA, and with it the BAAT
conjugation downstream, falls. The two branches still compete for one
set of CYP27A1 sites, oxygen, FDX1 and NADPH once inside.

Transport machinery, direction of return and any carrier are
unresolved, as the companion modules record: net entry only. The
sterol starts empty, so the default cell is unchanged. One sterol
leaves the cytosol per sterol delivered. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_akr1d1 import bile_diol as cytosolic
from runs.contributions.l06_dhca_supply import bile_diol as inside
from runs.contributions.l06_terminal_sterol import SterolHandoff


class ChenodeoxycholateDiolEntry(SterolHandoff):
    source = (
        "Reactome R-HSA-193537 for the crossing; no rate is given "
        "there. Borrow the 1/T net entry of l06_terminal_sterol, as "
        "l03_triol_entry does, so all four sterols of this pathway "
        "cross alike. Net entry only, under matrix trapping by the "
        "side-chain oxidation."
    )


parts: tuple[Component, ...] = (
    ChenodeoxycholateDiolEntry(cyt=cytosolic, local=inside).named("l03b_cdca_diol_entry"),
)
# Both pools keep their declarations and starts with their owners in
# l06_akr1d1 and l06_dhca_supply. Illustrative: pulse the cytosolic diol
# and compare matrix DHCA with the entry rate at its value and lower.
start: dict[Stock, Quantity] = {}
