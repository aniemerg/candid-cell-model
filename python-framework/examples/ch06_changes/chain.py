"""A glycogen chain and one permitted change. The change has no rate."""

from dataclasses import dataclass, replace


@dataclass(frozen=True)
class Chain:
    """Chain c, attached to its bearer at the recorded linkage."""

    name: str
    attached_to: str  # glycogenin g
    length: int  # residues
    growing_end: str  # identity of the growing end
    extensions: int = 0  # extension count since this primer was completed


@dataclass(frozen=True)
class Account:
    """One chain and the two pools its extension touches. Nothing else is tracked."""

    chain: Chain
    udp_glucose: int  # the donor pool
    udp: int  # the product pool
    suitable_end: bool
    competent_assembly: bool  # supplied. Donor presence alone does not establish it.


class NotPermitted(ValueError):
    """The change was asked of a state that does not meet its needs."""


def extend(before: Account) -> Account:
    """What follows if the chain is extended by one residue.

    Needs a suitable end, a competent assembly and an available donor. It sets
    no rate and does not say that the change happened.
    """
    if not before.suitable_end:
        raise NotPermitted("The growing end is not suitable.")
    if not before.competent_assembly:
        raise NotPermitted("The assembly is not competent.")
    if before.udp_glucose < 1:
        raise NotPermitted("No donor is available.")
    chain = before.chain
    return replace(
        before,
        chain=replace(chain, length=chain.length + 1, extensions=chain.extensions + 1),
        udp_glucose=before.udp_glucose - 1,  # one UDP-glucose leaves the donor pool
        udp=before.udp + 1,  # one UDP enters the product pool
    )


def current_length(account: Account) -> int:
    return account.chain.length


def donor_use_due_to_extension(account: Account) -> int:
    """Cumulative. One donor for each extension since the primer was completed."""
    return account.chain.extensions


def primer_length(account: Account) -> int:
    """With no other length changes, current length is primer length plus extensions."""
    return account.chain.length - account.chain.extensions
