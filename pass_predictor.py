"""
지상국 가시성(pass) 계산 - 2단계

위성이 지상국에서 언제 보이는지 계산한다.
궤도 위 데이터센터는 지상국이 보이는 동안에만 데이터를 주고받을 수 있으므로,
이 통신 창(communication window)이 모든 자원 스케줄링의 기본 제약이 된다.
"""

import datetime
import math

from sgp4.api import Satrec, jday

from sat_tracker import (
    WGS84_A,
    WGS84_E2,
    fetch_tle,
    gmst_from_jd,
)

# 지상국: 서울
GROUND_STATION = {
    "name": "Seoul",
    "lat": 37.5665,
    "lon": 126.9780,
    "alt_km": 0.038,  # 해발 약 38m
}

# 이 고도각 이상일 때 통신 가능으로 본다.
# 0도는 수평선이라 실제로는 건물/산에 가린다. 보통 10도를 기준으로 잡는다.
MIN_ELEVATION_DEG = 10.0


def geodetic_to_ecef(lat_deg, lon_deg, alt_km):
    """지상국의 위도/경도/고도를 ECEF 좌표(km)로 변환."""
    lat = math.radians(lat_deg)
    lon = math.radians(lon_deg)

    n = WGS84_A / math.sqrt(1 - WGS84_E2 * math.sin(lat) ** 2)

    x = (n + alt_km) * math.cos(lat) * math.cos(lon)
    y = (n + alt_km) * math.cos(lat) * math.sin(lon)
    z = (n * (1 - WGS84_E2) + alt_km) * math.sin(lat)

    return x, y, z


def eci_to_ecef(r, theta):
    """GMST 각도만큼 회전시켜 ECI를 ECEF로 변환."""
    x, y, z = r
    return (
        x * math.cos(theta) + y * math.sin(theta),
        -x * math.sin(theta) + y * math.cos(theta),
        z,
    )


def look_angles(sat_ecef, station):
    """
    지상국에서 본 위성의 고도각(elevation)과 방위각(azimuth)을 계산한다.

    지상국 기준 지역 좌표계(South-East-Zenith)로 옮긴 뒤 각도를 구한다.
    """
    lat = math.radians(station["lat"])
    lon = math.radians(station["lon"])

    gx, gy, gz = geodetic_to_ecef(station["lat"], station["lon"], station["alt_km"])

    # 지상국 -> 위성 벡터
    dx = sat_ecef[0] - gx
    dy = sat_ecef[1] - gy
    dz = sat_ecef[2] - gz

    # ECEF -> 지역 좌표계 (남/동/천정)
    south = (
        math.sin(lat) * math.cos(lon) * dx
        + math.sin(lat) * math.sin(lon) * dy
        - math.cos(lat) * dz
    )
    east = -math.sin(lon) * dx + math.cos(lon) * dy
    zenith = (
        math.cos(lat) * math.cos(lon) * dx
        + math.cos(lat) * math.sin(lon) * dy
        + math.sin(lat) * dz
    )

    distance = math.sqrt(dx * dx + dy * dy + dz * dz)

    elevation = math.degrees(math.asin(zenith / distance))

    azimuth = math.degrees(math.atan2(-east, south))
    azimuth = (azimuth + 180) % 360  # 북쪽 기준 시계방향으로 보정

    return elevation, azimuth, distance


def elevation_at(satrec, station, when):
    """특정 시각의 고도각과 거리를 반환. 계산 실패 시 None."""
    seconds = when.second + when.microsecond / 1e6
    jd, fr = jday(when.year, when.month, when.day, when.hour, when.minute, seconds)

    error, r, v = satrec.sgp4(jd, fr)
    if error != 0:
        return None

    theta = gmst_from_jd(jd, fr)
    sat_ecef = eci_to_ecef(r, theta)

    return look_angles(sat_ecef, station)


def find_passes(satrec, station, start, hours=24, step_seconds=30):
    """
    주어진 기간 동안의 가시 구간을 찾는다.

    step_seconds 간격으로 훑으면서 고도각이 기준을 넘는 구간을 묶는다.
    경계는 이분법으로 1초 이내까지 좁힌다.
    """
    passes = []
    current = None

    total_steps = int(hours * 3600 / step_seconds)
    prev_time = None
    prev_visible = False

    for i in range(total_steps + 1):
        t = start + datetime.timedelta(seconds=i * step_seconds)
        result = elevation_at(satrec, station, t)
        if result is None:
            continue

        elev, azim, dist = result
        visible = elev >= MIN_ELEVATION_DEG

        if visible and not prev_visible:
            # 진입 경계를 정밀화
            aos = _refine_boundary(satrec, station, prev_time, t) if prev_time else t
            current = {
                "aos": aos,
                "max_elev": elev,
                "max_elev_time": t,
                "min_range": dist,
            }
        elif visible and current:
            if elev > current["max_elev"]:
                current["max_elev"] = elev
                current["max_elev_time"] = t
            if dist < current["min_range"]:
                current["min_range"] = dist
        elif not visible and prev_visible and current:
            los = _refine_boundary(satrec, station, prev_time, t)
            current["los"] = los
            current["duration_s"] = (los - current["aos"]).total_seconds()
            passes.append(current)
            current = None

        prev_time = t
        prev_visible = visible

    return passes


def _refine_boundary(satrec, station, t_before, t_after, iterations=12):
    """이분법으로 가시 경계 시각을 1초 이내까지 좁힌다."""
    lo, hi = t_before, t_after

    for _ in range(iterations):
        mid = lo + (hi - lo) / 2
        result = elevation_at(satrec, station, mid)
        if result is None:
            break
        if result[0] >= MIN_ELEVATION_DEG:
            hi = mid
        else:
            lo = mid

    return hi


def main():
    print("TLE 받아오는 중...")
    name, line1, line2 = fetch_tle()
    satrec = Satrec.twoline2rv(line1, line2)

    start = datetime.datetime.now(datetime.timezone.utc)
    kst = datetime.timezone(datetime.timedelta(hours=9))

    print(f"위성   : {name}")
    print(f"지상국 : {GROUND_STATION['name']} "
          f"({GROUND_STATION['lat']:.4f}, {GROUND_STATION['lon']:.4f})")
    print(f"기준   : 고도각 {MIN_ELEVATION_DEG:.0f}도 이상")
    print(f"기간   : 지금부터 24시간\n")

    passes = find_passes(satrec, GROUND_STATION, start, hours=24)

    if not passes:
        print("24시간 내 가시 구간이 없습니다.")
        return

    print(f"{'#':>2}  {'시작(KST)':<10} {'종료(KST)':<10} {'지속':>7} "
          f"{'최대고도':>8} {'최근접':>10}")
    print("-" * 56)

    total = 0.0
    for i, p in enumerate(passes, 1):
        aos = p["aos"].astimezone(kst)
        los = p["los"].astimezone(kst)
        dur = p["duration_s"]
        total += dur

        print(f"{i:>2}  {aos.strftime('%H:%M:%S'):<10} {los.strftime('%H:%M:%S'):<10} "
              f"{int(dur // 60):>3}분{int(dur % 60):02d}초 "
              f"{p['max_elev']:>7.1f}° {p['min_range']:>8.0f}km")

    print("-" * 56)
    print(f"총 {len(passes)}회 통과, 통신 가능 시간 합계 "
          f"{int(total // 60)}분 {int(total % 60)}초")
    print(f"하루 중 비율: {total / 86400 * 100:.2f}%")


if __name__ == "__main__":
    main()
