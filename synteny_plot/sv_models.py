# -*- coding: utf-8 -*-
"""Data structures for structural variant events."""


class SVEvent:
    """Represents a detected structural variant between two genomes."""

    __slots__ = (
        "sv_type", "pair",
        "ref_chr", "ref_pos",
        "qry_chr", "qry_pos",
        "size", "confidence",
        "support_blocks", "description", "evidence", "event_id", "direction",
        "ref_start", "ref_end", "qry_start", "qry_end",
    )

    def __init__(
        self,
        sv_type,
        pair,
        ref_chr,
        ref_pos,
        qry_chr,
        qry_pos,
        size,
        confidence=None,
        support_blocks=None,
        description="",
        evidence=None,
        ref_interval=None,
        qry_interval=None,
    ):
        self.sv_type = sv_type
        self.pair = pair
        self.ref_chr = ref_chr
        self.ref_pos = ref_pos
        self.qry_chr = qry_chr
        self.qry_pos = qry_pos
        self.size = size
        self.confidence = confidence
        self.support_blocks = support_blocks or []
        self.description = description
        self.event_id = ""
        self.direction = "UNKNOWN"
        self.evidence = evidence or {}
        self.ref_start, self.ref_end = ref_interval or (None, None)
        self.qry_start, self.qry_end = qry_interval or (None, None)

    def to_dict(self):
        return {
            "sv_type": self.sv_type,
            "pair": self.pair,
            "ref_chr": self.ref_chr,
            "ref_pos": self.ref_pos,
            "qry_chr": self.qry_chr,
            "qry_pos": self.qry_pos,
            "size": self.size,
            "confidence": round(self.confidence, 4) if self.confidence is not None else None,
            "description": self.description,
            "block_count": len(self.support_blocks),
            "event_id": self.event_id,
            "direction": self.direction,
            "ref_start": self.ref_start,
            "ref_end": self.ref_end,
            "qry_start": self.qry_start,
            "qry_end": self.qry_end,
            "evidence": self.evidence,
        }
