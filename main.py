from fastapi import FastAPI
from fastapi.middleware.cors import CORSMiddleware
from skyfield.api import Topos, load, EarthSatellite
from datetime import datetime
import requests
import random

app = FastAPI()

app.add_middleware(
    CORSMiddleware,
    allow_origins=["*"],
    allow_methods=["*"],
    allow_headers=["*"],
)

# 궤도 계산을 위한 데이터 로드 (한 번만 로드)
ts = load.timescale()

# 스타링크 TLE 데이터를 가져오는 함수
def get_real_tle():
    # 스타링크 위성들의 최신 TLE 데이터 주소
    url = "https://celestrak.org/NORAD/elements/gp.php?GROUP=starlink&FORMAT=tle"
    response = requests.get(url)
    lines = response.text.strip().split('\n')
    return lines

@app.get("/api/telemetry")
def get_telemetry():
    try:
        tle_lines = get_real_tle()
        satellites = []
        now = ts.now()

        # 상위 10개의 위성 위치만 계산 (너무 많으면 브라우저가 힘들어할 수 있음)
        for i in range(0, 30, 3):  # 3줄이 한 묶음 (이름, TLE1, TLE2)
            name = tle_lines[i].strip()
            line1 = tle_lines[i+1]
            line2 = tle_lines[i+2]
            
            satellite = EarthSatellite(line1, line2, name, ts)
            geocentric = satellite.at(now)
            subpoint = geocentric.subpoint()

            satellites.append({
                "name": name,
                "lat": subpoint.latitude.degrees,
                "lon": subpoint.longitude.degrees,
                "alt": subpoint.elevation.km,
                "cpu": random.randint(20, 45),  # CPU/BAT은 시뮬레이션 유지
                "battery": random.randint(85, 100)
            })

        return satellites
    except Exception as e:
        print(f"Error: {e}")
        return []

if __name__ == "__main__":
    import uvicorn
    uvicorn.run(app, host="0.0.0.0", port=8000)