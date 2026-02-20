import math

import pytest

from SpatialId.common.exception import SpatialIdError
from SpatialId.common.object import enum
from SpatialId.shape.point import (
    f_get_point_on_spatial_id,
    f_get_points_on_spatial_ids,
    get_point_on_spatial_id,
    get_points_on_spatial_ids,
)


def _assert_point_equal(actual, expected, tol: float = 1e-12) -> None:
    assert math.isclose(actual.lon, expected.lon, abs_tol=tol)
    assert math.isclose(actual.lat, expected.lat, abs_tol=tol)
    assert math.isclose(actual.alt, expected.alt, abs_tol=tol)


def test_get_points_on_spatial_ids_center_matches_single_api():
    spatial_ids = [
        "18/232837/103222/18/32",
        "16/58209/25805/26/852",
        "14/5535/9872/1/1",
    ]

    actual = get_points_on_spatial_ids(spatial_ids, enum.Point_Option.CENTER, 4326)
    expected = [
        get_point_on_spatial_id(spatial_id, enum.Point_Option.CENTER, 4326)[0]
        for spatial_id in spatial_ids
    ]

    assert len(actual) == len(expected)
    for actual_point, expected_point in zip(actual, expected):
        _assert_point_equal(actual_point, expected_point)


def test_get_points_on_spatial_ids_vertex_matches_single_api():
    spatial_ids = [
        "18/232837/103222/18/32",
        "10/1023/1023/1/1",
    ]

    actual = get_points_on_spatial_ids(spatial_ids, enum.Point_Option.VERTEX, 4326)
    expected = []
    for spatial_id in spatial_ids:
        expected.extend(get_point_on_spatial_id(spatial_id, enum.Point_Option.VERTEX, 4326))

    assert len(actual) == len(expected)
    for actual_point, expected_point in zip(actual, expected):
        _assert_point_equal(actual_point, expected_point)


def test_f_get_points_on_spatial_ids_center_matches_single_api():
    spatial_ids = [
        "18/32/232837/103222",
        "16/852/58209/25805",
    ]

    actual = f_get_points_on_spatial_ids(spatial_ids, enum.Point_Option.CENTER, 4326)
    expected = [
        f_get_point_on_spatial_id(spatial_id, enum.Point_Option.CENTER, 4326)[0]
        for spatial_id in spatial_ids
    ]

    assert len(actual) == len(expected)
    for actual_point, expected_point in zip(actual, expected):
        _assert_point_equal(actual_point, expected_point)


def test_get_points_on_spatial_ids_raises_for_invalid_option():
    with pytest.raises(SpatialIdError):
        get_points_on_spatial_ids(["18/232837/103222/18/32"], None, 4326)


def test_get_points_on_spatial_ids_raises_for_invalid_spatial_id():
    with pytest.raises(SpatialIdError):
        get_points_on_spatial_ids(["invalid"], enum.Point_Option.CENTER, 4326)
