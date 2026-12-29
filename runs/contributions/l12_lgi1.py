"""O95970. PMC4522810, mammalian hippocampal synapses. LGI1
regulation of synaptic AMPA receptors requires ADAM22 and PSD95.
Test stabilization of existing gamma8–PSD95 contacts. Extracellular
LGI1 binds ADAM22, whose cytoplasmic tail engages the scaffold.
Index cleft material as in l11_eaat2. Omit transsynaptic partners.

Vary mature cleft LGI1 at matched ADAM22 and compare sodium entry
and DLG4 availability for NMDA receptors. Final contact retains
one LGI1–ADAM22 unit, one AMPAR, two gamma8 and one DLG4. Bound
channels retain the existing conductance and ligand dependence.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l11_cacng8 as ampa
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ReceptorContact(BAF45Binding):
    source = (
        "Assume one accessible ligand per ADAM22 with 1/(U T) "
        "binding and 2 T dwell. Assume an available PSD95 domain "
        "on a retained receptor, 4 T residence as for gamma8. "
        "Release the accessory contact before scaffold loss."
    )


ligand, receptor, pair, anchored = states = tuple(cell.stock(cytosol, name, U) for name in (
    "cleft_lgi1", "surface_adam22", "lgi1_adam22", "lgi1_adam22_dlg4_gamma8_ampa",
))
parts: tuple[Component, ...] = (
    ReceptorContact(scaffold=receptor, partner=ligand, assembled=pair).named("adam22_lgi1"),
    ReceptorContact(scaffold=pair, partner=ampa.retained, assembled=anchored,
                    release=0.25 / T).named("adam22_ampa_retention"),
    # LGI1 here and LGI4 in l02_lgi4_adam22 both draw on free ADAM22.
    Access(pool=receptor).named("surface_adam22_access"),
    Access(pool=pair).named("lgi1_adam22_access"),
    Access(pool=ampa.retained).named("dlg4_gamma8_ampa_access"),
    ampa.LocalGlua2(receptors=anchored, ligand=ampa.outside, bath=ampa.sodium_out,
                    cyt=ampa.sodium_in).named("adam22_ampa_entry"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
