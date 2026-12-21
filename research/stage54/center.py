"""Recenter the central canonical exterior boxes, using the Stage 51 procedure."""
from refine import G, OUT
from exterior import refine


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    assert G.CASES[17]==('.001',20,'0')
    refine(17,OUT/'exterior_17.jsonl.gz')
