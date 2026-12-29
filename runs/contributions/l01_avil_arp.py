"""Link the AVIL–PLCE1 cortical pulse to Arp2/3-dependent growth.

PMID 29058690 Fig 5, human podocyte data place Arp2/3 downstream
of AVIL and PLCE1. Test enhanced side recruitment as one possible
coupling. Use DAG as a permissive readout, without assuming direct
binding or assigning the intervening nucleation-promoting factor.
Isolate a pulse with other DAG sources absent.

Compare branch additions with fixed AVIL bridges and different PLCE1
input. Each recruitment transfers one intact mobile complex to the
shared bound pool. Neither the bridge nor DAG supplies daughter
material. All growth consumes ACTB through l01_arp.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_arp import free, bound, filament
from runs.contributions.l01_avil import bound as bundle, dag, enzyme


class PodocyteRecruitment(Component):
    source = (
        "Borrow basal side capture 0.7/(U T) as the maximal increment. "
        "Assume independent 1 U half-responses to bundle, available "
        "PLC and DAG. Use free polymer outside the bundled fraction."
    )
    available: Stock = reads_amount(U)
    attached: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    bridges: Stock = reads_amount(U)
    plc: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    capture = parameter(0.7 / (U * T), nonnegative=True)
    _site = bridges / (1 * U + bridges) * plc / (1 * U + plc)
    recruit = flow(source=available, target=attached,
                   rate=capture * available * polymer * _site * lipid / (1 * U + lipid),
                   publish_total=True)


parts: tuple[Component, ...] = (
    PodocyteRecruitment(available=free, attached=bound, polymer=filament,
                        bridges=bundle, plc=enzyme, lipid=dag),
)
start: dict[Stock, Quantity] = {}
