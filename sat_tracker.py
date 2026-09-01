"""
ISS 위치 추적 - 1단계
TLE를 받아서 현재 위성의 위도/경도/고도를 계산한다.
"""

import datetime
import math

import requests
from sgp4.api import Satrec, jday

# ISS (ZARYA)의 NORAD 카탈로그 번호
ISS_CATNR = 25544
TLE_URL = f"https://celestrak.org/NORAD/elements/gp.php?CATNR={ISS_CATNR}&FORMAT=tle"

# WGS84 지구 타원체 상수
WGS84_A = 6378.137          # 적도 반지름 (km)
WGS84_F = 1 / 298.257223563  # 편평률
WGS84_E2 = WGS84_F * (2 - WGS84_F)


import os
import time

TLE_CACHE_FILE = "tle_cache.txt"
TLE_CACHE_HOURS = 6


def fetch_tle(url=TLE_URL, use_cache=True):
    """Celestrak에서 TLE를 받아온다. 캐시가 최신이면 그걸 쓴다."""
    # 캐시가 충분히 최신이면 재사용
    if use_cache and os.path.exists(TLE_CACHE_FILE):
        age_hours = (time.time() - os.path.getmtime(TLE_CACHE_FILE)) / 3600
        if age_hours < TLE_CACHE_HOURS:
            with open(TLE_CACHE_FILE) as f:
                lines = [l.strip() for l in f if l.strip()]
            if len(lines) >= 3:
                return lines[0], lines[1], lines[2]

    try:
        response = requests.get(url, timeout=30)
        response.raise_for_status()
        lines = [l.strip() for l in response.text.splitlines() if l.strip()]

        if len(lines) < 3:
            raise ValueError(f"TLE 형식이 예상과 다릅니다:\n{response.text[:200]}")

        with open(TLE_CACHE_FILE, "w") as f:
            f.write("\n".join(lines[:3]))

        return lines[0], lines[1], lines[2]

    except requests.RequestException as e:
        # 서버가 죽었어도 오래된 캐시가 있으면 그걸로 돈다
        if os.path.exists(TLE_CACHE_FILE):
            print(f"경고: TLE 요청 실패 ({e.__class__.__name__}), 캐시 사용")
            with open(TLE_CACHE_FILE) as f:
                lines = [l.strip() for l in f if l.strip()]
            return lines[0], lines[1], lines[2]
        raise

def gmst_from_jd(jd, fr):
    """율리우스일로부터 그리니치 항성시(GMST)를 라디안으로 계산."""
    # J2000.0 기준 경과 율리우스 세기
    t = (jd - 2451545.0 + fr) / 36525.0

    # IAU 1982 GMST 공식 (초 단위)
    gmst_sec = (
        67310.54841
        + (876600.0 * 3600.0 + 8640184.812866) * t
        + 0.093104 * t * t
        - 6.2e-6 * t * t * t
    )

    # 초 -> 라디안 (하루 = 86400초 = 2pi)
    gmst_rad = (gmst_sec % 86400.0) * (2 * math.pi / 86400.0)
    return gmst_rad % (2 * math.pi)


def eci_to_geodetic(r, jd, fr):
    """
    ECI 좌표(km)를 위도/경도/고도로 변환한다.

    1) GMST만큼 회전시켜 ECI -> ECEF
    2) ECEF -> 측지 좌표 (반복법)
    """
    x, y, z = r

    # 1) ECI -> ECEF: 지구 자전만큼 역회전
    theta = gmst_from_jd(jd, fr)
    x_ecef = x * math.cos(theta) + y * math.sin(theta)
    y_ecef = -x * math.sin(theta) + y * math.cos(theta)
    z_ecef = z

    # 2) ECEF -> 측지 좌표
    lon = math.atan2(y_ecef, x_ecef)

    p = math.sqrt(x_ecef**2 + y_ecef**2)
    lat = math.atan2(z_ecef, p * (1 - WGS84_E2))  # 초기 추정값

    # 편평률 때문에 위도는 반복으로 수렴시킨다
    for _ in range(10):
        n = WGS84_A / math.sqrt(1 - WGS84_E2 * math.sin(lat) ** 2)
        alt = p / math.cos(lat) - n
        lat_new = math.atan2(z_ecef, p * (1 - WGS84_E2 * n / (n + alt)))
        if abs(lat_new - lat) < 1e-12:
            lat = lat_new
            break
        lat = lat_new

    n = WGS84_A / math.sqrt(1 - WGS84_E2 * math.sin(lat) ** 2)
    alt = p / math.cos(lat) - n

    return math.degrees(lat), math.degrees(lon), alt


def get_position(satrec, when=None):
    """주어진 시각(UTC)의 위성 위치를 위도/경도/고도로 반환."""
    if when is None:
        when = datetime.datetime.now(datetime.timezone.utc)

    # 마이크로초까지 넘겨야 오차가 줄어든다.
    # 1초 오차 = LEO 위성 기준 약 7.7km 오차
    seconds = when.second + when.microsecond / 1e6
    jd, fr = jday(when.year, when.month, when.day, when.hour, when.minute, seconds)

    error, r, v = satrec.sgp4(jd, fr)
    if error != 0:
        raise RuntimeError(f"SGP4 계산 실패 (에러 코드 {error})")

    lat, lon, alt = eci_to_geodetic(r, jd, fr)

    # 속도 크기 (km/s)
    speed = math.sqrt(v[0] ** 2 + v[1] ** 2 + v[2] ** 2)

    return {
        "time_utc": when,
        "lat": lat,
        "lon": lon,
        "alt_km": alt,
        "speed_kms": speed,
    }


def main():
    print("TLE 받아오는 중...")
    name, line1, line2 = fetch_tle()
    print(f"대상: {name}\n")

    satrec = Satrec.twoline2rv(line1, line2)
    pos = get_position(satrec)

    print(f"시각(UTC) : {pos['time_utc'].strftime('%Y-%m-%d %H:%M:%S')}")
    print(f"위도      : {pos['lat']:+.4f}")
    print(f"경도      : {pos['lon']:+.4f}")
    print(f"고도      : {pos['alt_km']:.1f} km")
    print(f"속도      : {pos['speed_kms']:.2f} km/s")


if __name__ == "__main__":
    main()
