"""
일영 구간 및 전력 예산 모델 - 3단계

궤도 위 연산의 진짜 제약은 통신이 아니라 전력이다.
위성은 태양광으로 발전하지만, 궤도를 돌며 지구 그림자(일영)에 들어가면
배터리로만 버텨야 한다. 이 모델은 언제 발전이 가능한지, 배터리가 얼마나
남는지, 연산에 쓸 수 있는 여유 전력이 얼마인지를 계산한다.
"""

import datetime
import math

from sgp4.api import Satrec, jday

from sat_tracker import fetch_tle, gmst_from_jd

# --- 물리 상수 ---
EARTH_RADIUS_KM = 6378.137
AU_KM = 149597870.7          # 천문단위
SOLAR_FLUX = 1361.0          # 태양 상수 (W/m^2)

# --- 위성 전력 시스템 사양 (가정값) ---
# 소형 궤도 데이터센터 노드를 상정한 값. 실제 설계에 맞춰 조정한다.
SOLAR_PANEL_AREA_M2 = 60.0  # 태양전지판 면적
SOLAR_EFFICIENCY = 0.30      # 변환 효율 (최신 3중접합 셀 기준)
BATTERY_CAPACITY_WH = 15000.0 # 배터리 용량
BATTERY_MIN_SOC = 0.30       # 이 아래로는 안 쓴다 (배터리 수명 보호)
BUS_POWER_W = 180.0          # 통신/자세제어/열제어 등 기본 소모
COMPUTE_POWER_W = 15000.0     # 연산 장비 최대 소모


def sun_position_eci(jd, fr):
    """
    간이 태양 위치 계산 (ECI, km).
    저정밀 공식이지만 일영 판정에는 충분하다. 오차 약 0.01도.
    """
    t = (jd - 2451545.0 + fr) / 36525.0

    # 평균 황경과 평균 근점이각
    mean_lon = (280.460 + 36000.771 * t) % 360
    mean_anom = math.radians((357.528 + 35999.050 * t) % 360)

    # 중심차 보정을 더한 실제 황경
    ecl_lon = math.radians(
        mean_lon
        + 1.915 * math.sin(mean_anom)
        + 0.020 * math.sin(2 * mean_anom)
    )

    # 황도 경사각
    obliquity = math.radians(23.439 - 0.013 * t)

    # 지구-태양 거리 (AU)
    r_au = 1.00014 - 0.01671 * math.cos(mean_anom) - 0.00014 * math.cos(2 * mean_anom)
    r_km = r_au * AU_KM

    return (
        r_km * math.cos(ecl_lon),
        r_km * math.cos(obliquity) * math.sin(ecl_lon),
        r_km * math.sin(obliquity) * math.sin(ecl_lon),
    )


def is_sunlit(sat_eci, sun_eci):
    """
    위성이 햇빛을 받는지 판정한다 (원통형 그림자 모델).

    태양 방향 단위벡터에 위성 위치를 투영해서,
    태양 반대편에 있으면서 지구 반경 안쪽으로 가려지면 일영이다.
    """
    sun_mag = math.sqrt(sum(c * c for c in sun_eci))
    sun_unit = [c / sun_mag for c in sun_eci]

    # 위성 위치를 태양 방향으로 투영
    proj = sum(sat_eci[i] * sun_unit[i] for i in range(3))

    if proj > 0:
        return True  # 태양 쪽 반구 - 무조건 햇빛

    # 태양 반대편: 지구 그림자 원통 안인지 확인
    perp_sq = sum(sat_eci[i] ** 2 for i in range(3)) - proj * proj
    return math.sqrt(perp_sq) > EARTH_RADIUS_KM


def solar_power_w():
    """태양전지판 발전량 (W). 일단 항상 태양을 향한다고 가정."""
    return SOLAR_FLUX * SOLAR_PANEL_AREA_M2 * SOLAR_EFFICIENCY


def simulate_power(satrec, start, hours=24, step_seconds=60,
                   compute_duty=1.0):
    """
    전력 수지를 시뮬레이션한다.

    compute_duty: 연산 장비 가동률 (0.0 ~ 1.0)
    반환: 시계열 데이터와 요약 통계
    """
    samples = []
    soc = 1.0  # 배터리 잔량 비율 (State of Charge), 만충에서 시작
    step_h = step_seconds / 3600.0

    generation = solar_power_w()
    consumption = BUS_POWER_W + COMPUTE_POWER_W * compute_duty

    eclipse_seconds = 0
    brownout_seconds = 0  # 전력 부족으로 연산을 멈춰야 하는 시간

    steps = int(hours * 3600 / step_seconds)

    for i in range(steps):
        t = start + datetime.timedelta(seconds=i * step_seconds)
        sec = t.second + t.microsecond / 1e6
        jd, fr = jday(t.year, t.month, t.day, t.hour, t.minute, sec)

        error, r, v = satrec.sgp4(jd, fr)
        if error != 0:
            continue

        sun = sun_position_eci(jd, fr)
        sunlit = is_sunlit(r, sun)

        if not sunlit:
            eclipse_seconds += step_seconds

        # 전력 수지
        power_in = generation if sunlit else 0.0
        net_w = power_in - consumption

        # 배터리가 하한에 닿으면 연산을 멈춘다
        if soc <= BATTERY_MIN_SOC and net_w < 0:
            brownout_seconds += step_seconds
            net_w = power_in - BUS_POWER_W  # 연산 정지, 기본 소모만

        soc += (net_w * step_h) / BATTERY_CAPACITY_WH
        soc = max(BATTERY_MIN_SOC, min(1.0, soc))

        samples.append({
            "time": t,
            "sunlit": sunlit,
            "soc": soc,
            "net_w": net_w,
        })

    return {
        "samples": samples,
        "eclipse_seconds": eclipse_seconds,
        "brownout_seconds": brownout_seconds,
        "generation_w": generation,
        "consumption_w": consumption,
        "min_soc": min(s["soc"] for s in samples) if samples else 0,
    }


def find_max_duty(satrec, start, hours=24):
    """
    전력이 고갈되지 않는 최대 연산 가동률을 이분법으로 찾는다.
    이 값이 곧 '궤도에서 지속 가능한 연산량'이다.
    """
    lo, hi = 0.0, 1.0

    for _ in range(12):
        mid = (lo + hi) / 2
        result = simulate_power(satrec, start, hours=hours,
                                step_seconds=120, compute_duty=mid)
        if result["brownout_seconds"] > 0:
            hi = mid
        else:
            lo = mid

    return lo


def main():
    print("TLE 받아오는 중...")
    name, line1, line2 = fetch_tle()
    satrec = Satrec.twoline2rv(line1, line2)

    start = datetime.datetime.now(datetime.timezone.utc)

    print(f"위성: {name}\n")

    print("[ 전력 시스템 ]")
    print(f"  태양전지판   : {SOLAR_PANEL_AREA_M2:.0f} m2, 효율 {SOLAR_EFFICIENCY:.0%}")
    print(f"  발전량       : {solar_power_w():.0f} W (일조 시)")
    print(f"  배터리       : {BATTERY_CAPACITY_WH:.0f} Wh "
          f"(하한 {BATTERY_MIN_SOC:.0%})")
    print(f"  기본 소모    : {BUS_POWER_W:.0f} W")
    print(f"  연산 장비    : {COMPUTE_POWER_W:.0f} W (최대)\n")

    result = simulate_power(satrec, start, hours=24, compute_duty=1.0)

    ecl_min = result["eclipse_seconds"] / 60
    print("[ 일영 구간 - 24시간 ]")
    print(f"  일영 시간    : {ecl_min:.0f}분 "
          f"({result['eclipse_seconds'] / 86400 * 100:.1f}%)")
    print(f"  일조 시간    : {(86400 - result['eclipse_seconds']) / 60:.0f}분\n")

    print("[ 연산 100% 가동 시 ]")
    print(f"  소모 전력    : {result['consumption_w']:.0f} W")
    print(f"  최저 배터리  : {result['min_soc']:.1%}")
    if result["brownout_seconds"] > 0:
        print(f"  전력 부족    : {result['brownout_seconds'] / 60:.0f}분 "
              f"(연산 중단 필요)")
    else:
        print(f"  전력 부족    : 없음")

    print("\n지속 가능한 최대 가동률 계산 중...")
    duty = find_max_duty(satrec, start)

    print(f"\n[ 결론 ]")
    print(f"  지속 가능 가동률 : {duty:.1%}")
    print(f"  실효 연산 전력   : {COMPUTE_POWER_W * duty:.0f} W")
    print(f"  하루 연산 에너지 : {COMPUTE_POWER_W * duty * 24 / 1000:.2f} kWh")


if __name__ == "__main__":
    main()
