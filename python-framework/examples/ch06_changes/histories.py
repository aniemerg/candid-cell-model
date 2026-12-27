"""Two histories that end with twelve residues. Only one owes the donor a debit."""

from .chain import Account, Chain, extend


def primer(length: int) -> Account:
    chain = Chain("c", attached_to="g", length=length, growing_end="e")
    return Account(chain, udp_glucose=2, udp=0, suitable_end=True, competent_assembly=True)


eleven_then_one = extend(primer(11))  # an eleven-residue primer and one stipulated extension
twelve_then_none = primer(12)  # a twelve-residue primer and none
