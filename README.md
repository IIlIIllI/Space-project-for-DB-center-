# Orbital Data Center Project

궤도 위 데이터센터를 위한 위성 추적 및 자원 스케줄링 연구 프로젝트.

## 현재 구현

sat_tracker.py - Celestrak의 공개 TLE를 받아 SGP4로 궤도를 전파하고,
ECI 좌표를 WGS84 측지 좌표(위도/경도/고도)로 변환한다.

- GMST 기반 ECI to ECEF 회전
- 지구 편평률을 반영한 반복 수렴 방식의 측지 위도 계산

## 실행

    pip install sgp4 requests
    python sat_tracker.py

## 다음 단계

- [ ] 공개 추적 데이터와 위치 오차 검증
- [ ] 지상국 가시성 계산
- [ ] 일영 구간 및 전력 예산 모델
- [ ] 전력/링크 제약 하의 궤도상 연산 스케줄링
