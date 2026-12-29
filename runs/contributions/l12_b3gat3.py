"""O94766 GO:0015018. Human GlcAT-I structure (JBC, PII
S0021925820889595) supports the protein-bound Gal-Gal-Xyl acceptor.
Require the complete trisaccharide and retain the protein site through
the first chondroitin reactions. No heparan preference inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_has1 import uronate
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.contributions.l06_csgalnact1 import linker
from runs.protein_turnover import degradation, synthesis


class LinkerCompletion(Component):
    source = (
        "Adopt l06_csgalnact1 rapid luminal donor replacement and 1 T "
        "transfer scale at unit inputs. One UDP-glucuronate supplies the "
        "terminal GlcA and leaves one Golgi UDP. Assume permissive metal "
        "availability and unresolved linker phosphorylation."
    )
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    completed: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=activity * active * donor * acceptor,
                     per_cycle=[move(1, donor, released), move(1, acceptor, completed)],
                     publish_extent=True)


enzyme = golgi_stock("active_b3gat3")
precursor = golgi_stock("gal_gal_xyl_protein")
completion = LinkerCompletion(active=enzyme, donor=uronate, acceptor=precursor,
                              completed=linker, released=udp)
supply = synthesis(enzyme, 0.1 * U / T, source="Balance Golgi delivery at unit enzyme.")
loss = degradation(enzyme, 0.1 / T, source="Borrow 10 T lifetime from chondroitin initiation.")
parts: tuple[Component, ...] = (completion, supply, loss)
# One synthetic cohort, dependent on the common uronate pulse.
start: dict[Stock, Quantity] = {enzyme: 1 * U, precursor: 1 * U}
