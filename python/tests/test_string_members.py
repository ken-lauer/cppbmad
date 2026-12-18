from __future__ import annotations

import pybmad
import pytest
from pybmad import AllEncompassingStruct, BeamInitStruct, CharacterAlloc1D, TestSubStruct


def test_string_member_default_is_empty():
    assert TestSubStruct().sr.file == ""


def test_string_member_roundtrip():
    s = TestSubStruct()
    s.sr.file = "lattice.bmad"
    assert s.sr.file == "lattice.bmad"


def test_string_member_trailing_whitespace_trimmed():
    # Fortran character(N) is space-padded; the getter trims trailing spaces.
    s = TestSubStruct()
    s.sr.file = "abc"
    assert s.sr.file == "abc"
    assert len(s.sr.file) == 3


def test_string_member_via_nested_struct():
    aes = AllEncompassingStruct()
    aes.type_0d.sr.file = "nested.bmad"
    assert aes.type_0d.sr.file == "nested.bmad"


def test_string_member_truncated_to_capacity():
    s = TestSubStruct()
    s.sr.file = "x" * 250
    assert len(s.sr.file) == 200  # character(200)


def test_fixed_char_array_index_and_iterate():
    dist = BeamInitStruct().distribution_type
    dist[0] = "ellipse"
    dist[-1] = "grid"
    assert dist[0] == "ellipse"
    assert dist[-1] == "grid"
    assert list(dist) == dist.to_list()
    assert next(iter(dist)) == "ellipse"
    with pytest.raises(IndexError):
        dist[len(dist)]


def test_character_alloc_view_index():
    c = CharacterAlloc1D(["ab", "cd"])
    assert c.view()[1] == "cd"


@pytest.mark.parametrize(
    ("kwargs", "expected_len"),
    [({}, 200), ({"str_len": 8}, 8)],
)
def test_character_alloc_from_list(kwargs, expected_len):
    c = CharacterAlloc1D(["a", "bb", "ccc"], **kwargs)
    assert c.to_list() == ["a", "bb", "ccc"]
    assert c.string_length() == expected_len


def test_character_alloc_from_list_grows_to_longest():
    c = CharacterAlloc1D(["x" * 250])
    assert c.string_length() == 250
    assert c[0] == "x" * 250


def test_list_implicitly_converts_to_character_alloc():
    res = pybmad.test.test_character_array(["a", "bb"], ["x", "y"])
    assert res.arr_out.to_list() == ["a", "bb"]
