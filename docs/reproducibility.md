# 재현성: 무엇이 결과를 바꾸는가, 그리고 어떻게 고정했는가

같은 코드와 같은 seed라도 **환경이 다르면 결과나 실행 여부가 달라졌다**. 이 프로젝트에서 실제로 일어난 경우와 그 대책.

## 1. 지금의 고정 규칙

| 무엇 | 고정 | 어디서 |
|---|---|---|
| PYTHIA (사건 생성) | **8.312** — WSL2 conda `pythia8`, 클라우드·CI `pythia8mc==8.312.1` | `environment/hic_explicit_lock.txt`, `environment/requirements-cloud.txt`, `.github/workflows/ci.yml` |
| PYTHIA (Module 5 PDF) | `pythia8mc==8.318.3` in `.venv-pdf` (8.312–8.317에는 `LHAGrid1` 생성자가 없음, #32) | `scripts/run_all_pythia.sh` m05, CI `pdf-arm` |
| MUSIC, iSS | 커밋 `85f4351`, `8b3e43b` | `scripts/m10_build_hydro.sh` → `external/hydro_versions.json` |
| SMASH | 태그 SMASH-3.2 (`a4ba6f4`) — 정확히 Pythia 8.312를 요구 | `scripts/m10_build_smash.sh` |
| Eigen (SMASH 빌드용) | 3.x만 — 없으면 3.4.0 헤더를 받음 (sha256 고정). conda-forge eigen 5는 SMASH-3.2가 읽지 못함 (#33) | `scripts/m10_build_smash.sh` |
| HEPData 표 | 기록 버전 + 표마다 sha256 | `data/raw/hepdata_*.json` |
| CMake | 주 버전이 달라도 되게 `-DCMAKE_POLICY_VERSION_MINIMUM=3.5` (#30) | 빌드 스크립트 |

`scripts/run_all_pythia.sh`는 시작할 때 `scripts/env_fingerprint.py`로 버전 목록(Python 패키지, PYTHIA 버전과 `LHAGrid1` 사용 가능
여부, cmake, 컴파일러, GSL, 외부 코드 커밋, git 커밋)을 `results/tables/env_fingerprint.json`에 쓴다. 결과와 함께 커밋한다.
기기 이름이나 사용자 이름은 적지 않는다.

## 2. 실제로 결과나 실행을 바꾼 것

| # | 무엇이 달랐나 | 증상 |
|---|---|---|
| #22, #24 | conda env에 pip `pythia8mc`를 설치 | conda PYTHIA의 XML 데이터가 덮어써져 시작 안 됨 |
| #26, #27 | PYTHIA 8.312 vs 8.318 | Angantyr `forceUnitWeight` 없음, HIInfo의 N_coll 정의가 다름 |
| #30 | CMake 3.28 (클라우드) vs 4.4 (WSL) | MUSIC/iSS 구성 실패 |
| #31 | HEPData 앞단의 자동 접근 규칙 | 같은 스크립트가 달마다 403 |
| #32 | pythia8mc 8.312 vs 8.318 | Module 5 PDF 클래스를 만들 수 없음 |
| Module 10 | 보정 사건 4개 (클라우드) vs 8개 (WSL) | s_factor 167 vs 156 — 통계, 환경 아님 (그래서 보정 사건 수를 16으로 늘림) |

## 3. CI (`.github/workflows/ci.yml`)

2026-12-06까지 CI는 **한 번도 실행 단계에 들어가지 못했다**: `actions/setup-python`의 `cache: pip`이 `requirements.txt`를 찾지
못해 첫 단계에서 실패했다 (이 브랜치의 모든 실행이 빨간불). `cache-dependency-path: environment/requirements-cloud.txt`로 고친 뒤
세 작업이 모두 통과했다 (커밋 6e64245). 빨간불을 오래 두면 진짜 실패를 알아볼 수 없게 된다 — 이것도 재현성 문제다.

- `python-arm`: 단위 테스트, Module 1 전체 사슬, 커밋된 결과와의 비교 (PYTHIA 8.312.1).
- `pdf-arm`: Module 5 테스트 (PYTHIA 8.318.3).
- `hydro-smoke`: MUSIC·iSS를 고정 커밋으로 빌드하고 사건 하나 (b = 9 fm, 0.4 fm 격자, 표본 100개, 약 1분):
  사슬이 도는지, 모든 강입자 PID를 아는지, ⟨pT⟩가 질량 순서인지, v₂ > 0인지 (`python analysis/m10_hydro.py smoke`).

## 4. 새 환경을 만들 때

```bash
pip install -r environment/requirements-cloud.txt          # 클라우드/CI (conda 없이)
python scripts/env_fingerprint.py                          # 무엇이 깔렸는지
python -m pytest -q                                        # Module 5는 8.318 venv가 없으면 건너뜀
python scripts/fetch_hepdata_records.py --check            # 표 파일이 provenance와 같은지
```
