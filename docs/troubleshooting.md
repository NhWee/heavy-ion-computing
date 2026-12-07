# 오답노트 — 실제로 만난 오류와 그 원인

각 항목: **증상 → 원인 → 해결 → 배운 점**.
"명령이 exit 0이었으니 됐다"를 신뢰하지 않기 위한 기록입니다.

---

## #1 uproot 5.7이 TTree 대신 RNTuple을 써버림

**증상**
```python
with uproot.recreate(out) as f:
    f["events"] = arrays          # awkward 배열 dict
```
로 만든 파일을 다시 열어 `f.classnames()`를 찍으면
```
{'events;1': 'ROOT::RNTuple', 'provenance;1': 'TObjString'}
```
TTree가 아니라 **RNTuple**이 나온다.

**원인**
uproot 5.7부터 `directory[name] = dict-of-arrays` 형태의 대입은 기본적으로
RNTuple로 기록된다. RNTuple은 TTree의 차세대 대체 컨테이너지만 ROOT 6.34 이상에서만
읽을 수 있고, 대부분의 실험 프레임워크·기존 매크로는 아직 TTree를 전제한다.

**해결**
`mktree()`로 명시적으로 TTree를 만들고 `extend()`로 채운다.
```python
tree = f.mktree("events", branch_types, counter_name=lambda n: "n" + n)
tree.extend(arrays)
```
`scripts/m01_make_toy_events.py --format rntuple`로 RNTuple을 선택할 수도 있게 남겨둠.

**배운 점**
파일을 쓰고 나면 **반드시 `classnames()`로 실제 컨테이너 타입을 확인**한다.
포맷 호환성은 "읽는 쪽의 ROOT 버전"이 결정한다.

---

## #2 여러 jagged branch가 counter branch를 공유하지 못함

**증상**
```python
f.mktree("events", types, counter_name=lambda _: "nparticle")
# struct.error: required argument is not an integer
```

**원인**
uproot 5.7.6에서 서로 다른 가변길이 branch들이 **같은 이름의 counter branch**를
공유하도록 강제하면 내부 직렬화가 깨진다. 기본값(`lambda c: "n"+c`)을 쓰면
`npx, npy, npz, nE, npdg` 처럼 counter가 5개나 생겨 파일이 지저분해진다.

**해결**
입자 변수들을 하나의 **record branch**로 묶는다.
```python
particle = ak.zip({"px":…, "py":…, "pz":…, "E":…, "pdg":…})
arrays = {"particle": particle, "has_z": …}
```
결과 branch 구조:
```
nparticle, particle_px, particle_py, particle_pz, particle_E, particle_pdg, has_z
```
이는 CMS NanoAOD의 `nMuon / Muon_pt / Muon_eta …` 와 정확히 같은 관례다.

**배운 점**
"보기 좋게" 만들려던 우회가 오히려 실제 실험 파일 구조와 일치했다.
HEP 파일 레이아웃은 대체로 이유가 있어서 그 모양이다.

---

## #3 numpy의 `clip`/`isin`은 awkward 배열에서 터진다

**증상**
```python
eta = np.arctanh(np.clip(pz / p, -1+1e-12, 1-1e-12))
# ValueError: cannot convert to RegularArray because subarray lengths are not regular
```

**원인**
awkward 배열은 numpy **ufunc**(`sqrt`, `hypot`, `arctanh`, `+`, `>` …)에 대해서만
element-wise 브로드캐스트를 지원한다. `np.clip`, `np.isin`은 ufunc이 아니라
`__array_function__` 디스패치이고, awkward는 이를 처리하려고 배열을 직사각형으로
만들려다 실패한다 — 이벤트마다 입자 수가 다르니 당연히 불가능하다.

**해결**
- `np.clip(x,-1,1)` → `x * (1 - 1e-12)` (|pz|/|p| ≤ 1 이 이미 보장됨)
- `np.isin(apdg, [211,321,2212])` → `(apdg==211)|(apdg==321)|(apdg==2212)`
- 꼭 필요하면 `ak.where`, 또는 `ak.flatten` 후 numpy로.

**배운 점**
jagged 데이터에서는 **ufunc만 쓴다**가 안전한 기본 규칙.

---

## #4 numpythia(PyPI PYTHIA 바인딩) 빌드 실패

**증상**
```
Error compiling Cython file: numpythia/src/_libnumpythia.pyx:25:0:
'cpython/cobject.pxd' not found
error: failed-wheel-build-for-install
```

**원인**
`numpythia` 1.3.1은 Python 2 시절의 `PyCObject` API에 의존한다. 이 API는 Python 3.2
에서 제거되었고 Cython도 해당 `.pxd`를 더 이상 제공하지 않는다. 패키지가 사실상
유지보수되지 않는 상태.

**해결**
클라우드 컨테이너에서는 PYTHIA를 포기한다. Module 2부터는 WSL2에서
`micromamba install pythia8` (conda-forge 공식 빌드, Python 바인딩 포함)을 쓴다.

**배운 점**
"PyPI에 이름이 있다"는 것이 "쓸 수 있다"를 뜻하지 않는다. HEP 소프트웨어는
**conda-forge가 사실상의 표준 배포 경로**다.

---

## #5 mounted 폴더에서 git이 `index.lock`을 지우지 못함

**증상**
```
warning: unable to unlink '.../.git/index.lock': Operation not permitted
```
이후 git 명령이 stale lock 때문에 막힘.

**원인**
Cowork 로컬 VM에서 Windows 폴더 마운트는 기본적으로 **삭제 권한이 없다**.
git은 거의 모든 명령에서 lock 파일을 만들고 지운다.

**해결**
세션에서 해당 폴더에 대한 삭제 권한을 요청해 승인받음. 이후 정상 동작.

**배운 점**
버전 관리를 마운트된 네트워크/가상 파일시스템 위에서 할 때는 삭제·파일잠금 권한을
먼저 확인한다.

---

## #6 float32로 저장한 4-momentum에서 질량을 되계산하면 안 된다

**증상**
저장된 `(px,py,pz,E)`에서 `m = sqrt(E²-p²)`를 다시 계산하면 파이온이
0.099–0.150 GeV로 흩어지고, 고-pT 입자에서는 음수 m²가 나와 0으로 clip된다.

**원인**
float32는 유효숫자 ~7자리. E ≈ |p| 인 상대론적 입자에서 `E²-p²`는 거의 완전한
상쇄(catastrophic cancellation)이고, 상대오차가 m²에 증폭된다.

**해결**
질량은 **되계산하지 말고 PDG ID로 조회**한다 (`particle` 패키지 또는
`hicpy.toy_generator.MASS`). 불변질량처럼 여러 입자를 합할 때는 합이 충분히
무거워(m ≫ 개별 오차) 문제가 없다 — Z→μμ의 91 GeV 피크는 float32로도 멀쩡하다.

**배운 점**
실험 파일이 pT/eta/phi/mass를 따로 저장하는 이유가 여기에 있다.

---

## #7 두 arm이 어긋나는 진짜 원인: 1/pT Jacobian을 어디서 적용하는가

**증상**
uproot arm과 ROOT arm이 같은 파일에서 불변 pT 수율을 몇 %씩 다르게 냈다
(실행 전 코드 검토에서 발견).

**원인**
불변 수율 $\frac{1}{2\pi p_{\rm T}}\frac{d^2N}{dp_{\rm T}d\eta}$ 에서 $1/p_{\rm T}$를
- Python 초판: **bin 중심** $p_{\rm T}$로 나눔 (히스토그램을 채운 뒤 일괄 처리)
- ROOT 매크로: `Fill(pt, 1/(2π·pt·Δη))` 로 **입자마다** 자기 $p_{\rm T}$ 사용

로그 bin은 폭이 넓어서(고-pT에서 한 bin이 수 GeV) 두 방식이 수 % 차이가 난다.

**해결**
둘 다 **입자별 가중치**로 통일. 물리적으로도 이쪽이 옳다 — bin 중심 근사는
bin 안에서 스펙트럼이 평평하다고 가정하는데, 급격히 떨어지는 스펙트럼에서는 거짓이다.
가중 히스토그램이므로 오차도 $\sqrt{N}$이 아니라 $\sqrt{\sum w_i^2}$ (= ROOT의 `Sumw2`).
`hist_weighted()` 헬퍼로 분리.

**부수 효과**
파이온 closure fit의 χ²/ndf가 0.91 → 0.50으로 개선. 편향이 있었다는 방증.

**배운 점**
같은 관측량의 두 구현이 어긋날 때 원인은 거의 항상 순서대로:
**bin edge → 정규화 → 컷 순서 → float 정밀도**. 이번엔 정규화였다.

---

## #8 "η = 0에서의 값"은 정의가 모호하다

**증상**
`dN/dη|_{η≈0}`을 uproot arm은 `argmin(|bin center|)`, ROOT arm은 `FindBin(0.0)`으로
잡았는데, bin edge가 0에 정확히 놓이면 **서로 다른 bin**을 고른다.

**해결**
"η=0의 bin 값" 대신 **|η| < 0.5 구간의 평균 밀도**를 세어서 정의
(`n_central / (N_ev · Δη)`, 히스토그램을 아예 거치지 않음). 두 arm 모두 동일.

**배운 점**
비교 가능한 숫자는 **binning에 의존하지 않게** 정의해야 한다.
실험 논문이 "dN/dη at midrapidity"를 쓸 때 항상 |η| 범위를 명시하는 이유.

---

## #9 WSL2 첫 실행 시 systemd 경고 / conda 환경의 SKIP 2건

**증상 1**
```
wsl: Failed to start the systemd user session for 'uno'. See journalctl for more details.
```
**원인/해결**: WSL2에서 systemd user session이 뜨지 않는 것은 흔한 경고이며
셸·컴파일·conda 사용에는 영향이 없다. 실제로 그 뒤 모든 설치와 검증이 정상 동작했다.
systemd 서비스(예: docker daemon)를 WSL 안에서 돌릴 때만 문제가 된다.

**증상 2**
`verify_environment.py`에서 `pyhepmc`와 `lhapdf`가 SKIP.

**원인/해결**
- `pyhepmc`: `environment.yml`에 `hepmc3`만 넣었는데 이건 **C++ 라이브러리와 헤더**만
  준다. Python 바인딩은 별도 패키지 `pyhepmc`. → environment.yml에 추가함.
- `lhapdf`: Module 6에서 설치 예정이라 의도적으로 SKIP. PDF set은 수 GB가 될 수
  있어 필요할 때 받는다.

**배운 점**
conda-forge에서 C++ 라이브러리 이름과 Python 바인딩 이름이 다른 경우가 흔하다
(`hepmc3` vs `pyhepmc`, `fastjet` vs `fastjet-cxx`). 검증 스크립트가 없었으면
Module 3에 가서야 알았을 것이다.

---

## #10 같은 seed, 같은 숫자인데 그림 파일이 매번 달라진다

**증상**
`run_all.sh`를 다시 돌리면 `m01_fit_results.json`의 숫자는 그대로인데
`git status`에 `results/figures/*.pdf|png` 8개가 전부 수정으로 뜬다.
`cmp`로 보면 바이트가 다르다.

**원인**
matplotlib이 PDF에는 `/CreationDate`, `/ModDate`, `/Producer`를, PNG에는
`Software` 텍스트 청크를 기본으로 심는다. 생성 **시각**과 matplotlib **버전**이
파일 안에 들어가므로, 같은 데이터로 그려도 같은 파일이 되지 않는다.

**해결**
`hicpy.style.save_figure()`가 `metadata={"CreationDate": None, ...}`로 그 필드를
비운다. 모든 분석 스크립트는 `fig.savefig()` 대신 이 함수를 쓴다.
`tests/test_m01_pipeline.py::test_figures_are_byte_reproducible`가 두 번 그려
바이트 비교로 이를 지킨다.

**배운 점**
"재현 가능"의 정의를 숫자에서 **파일**까지 넓히면 `git diff`가 곧 회귀 검출기가
된다. 그림이 바뀌었다는 것은 코드·설정·seed 중 하나가 바뀌었다는 뜻이어야 한다.

---

## #11 arm마다 cut 집합이 달랐다 (`pt < pt_max`)

**증상**
실행 전 코드 대조에서 발견. uproot arm의 $N_{\rm ch}$는
`pt_min < pT < pt_max`를, PyROOT arm과 C++ 매크로는 `pT > pt_min`만 적용하고
있었다. 반대로 uproot arm의 $p_{\rm T}$ 스펙트럼은 pT cut 없이 |η|만 걸고 있었다.

**원인**
cut을 세 곳에 따로 썼기 때문. `config/analysis.yaml`에는 `pt_max: 50.0`이
있지만 두 ROOT arm은 그 키를 읽지 않았다. 생성 범위가 60 GeV/c라
50–60 GeV/c 사이 입자가 실제로 존재하므로 숫자가 달라졌을 것이다.

**해결**
세 arm 모두 track 선택을 "하전 하드론 ∧ |η| < 0.8 ∧ pt_min < pT < pt_max"로
통일하고 $N_{\rm ch}$와 $p_{\rm T}$ 스펙트럼이 **같은 입자 집합**을 쓰게 했다.
$dN/d\eta$는 세 arm 모두 pT 상한 없이 `pT > pt_min`만 적용한다.
`m01_compare_arms.py`가 이제 네 히스토그램을 bin별로 비교하므로, 이런 차이는
다음부터 자동으로 잡힌다.

**배운 점**
"같은 분석"을 두 언어로 쓰면 cut 하나가 빠지는 건 시간문제다. 스칼라 요약 몇 개가
아니라 **히스토그램 전체**를 대조해야 하고, C++ 매크로처럼 설정 파일을 못 읽는
코드는 기본 인자 옆에 "config와 같아야 함"을 적는 것으로는 부족하다 — 대조
스크립트가 cut 값 자체를 비교해야 한다.

---

## #12 float32 가중치로 히스토그램을 채우면 희소한 bin의 오차가 0이 된다

**증상**
불변 $p_{\rm T}$ 수율의 6 GeV/c 위 bin들이 내용은 있는데 오차가 **정확히 0**.
`do_fit`은 오차 0인 점을 제외하므로 Tsallis fit 범위가 "우연히" 6 GeV/c에서
끝났고, 아무도 눈치채지 못했다. 내용 자체도 1/128의 배수로 양자화되어 있었다.

**원인**
ROOT 파일의 4-운동량은 float32로 저장된다(크기 때문; 맞는 선택). 그런데
`pt = np.hypot(px, py)`, `w = 1/(2π pt Δη)`가 전부 **float32로 전파**됐다.
`np.histogram(values, weights=w)`는 가중치를 정렬 후 **누적합**해서 bin 경계의
차이로 bin 내용을 구한다. 누적합이 float32로 전체 합(큰 수)에 도달하면 꼬리 bin의
차이는 그 수의 ulp 아래로 떨어진다. $w^2$는 더 작아서 꼬리에서 정확히 0.

**해결**
읽자마자 float64로 올린다 (`ak.values_astype(arr, np.float64)`), 그리고
`hist_weighted` / `hist_with_errors`는 인자의 dtype을 믿지 않고 float64로 캐스팅한다.
PyROOT arm의 `calcPt/calcEta`도 `RVec<double>`을 반환하도록 바꿨다 (C++ 매크로는
처음부터 double이었다). fit 범위는 이제 `config/analysis.yaml`의
`fits.tsallis_pt_range = [0.15, 6.0]`에 **명시**한다 — 범위가 "빈 bin이 나올 때까지"로
암묵적으로 정해지면 이런 버그가 숨는다.

**배운 점**
저장 정밀도와 연산 정밀도는 다른 문제다. float32 저장은 괜찮지만 그 값으로 합·누적합·
차이를 만들면 안 된다. 그리고 "fit이 잘 됐다"(χ²/ndf ≈ 1)는 fit에 **들어간 점들**에
대한 말이다 — 어떤 점이 왜 빠졌는지 보지 않으면 좋은 χ²는 아무것도 보증하지
않는다. 이 버그는 하전입자 정의를 바꾸다가(#11 다음 단계) 발견했다: 뮤온이 꼬리에
들어왔는데도 fit 범위가 늘어나지 않는 것이 이상했다.

---

## #13 `can't open file 'scripts/...'` / `micromamba ... can't modify the parent shell`

**증상 1**: `python scripts/m02_fetch_hepdata.py ...` → `No such file or directory`.
**원인/해결**: 홈 디렉토리에서 실행함. 이 저장소의 모든 명령은 **저장소 루트**에서
친다(상대 경로). WSL2의 저장소는 `/mnt/c/Users/Administrator/Claude/Projects/HIC analysis/heavy-ion-computing`.

**증상 2**: `micromamba activate hic` → `'micromamba' is running as a subprocess and
can't modify the parent shell`.
**원인/해결**: 새 터미널에서 셸 hook이 안 읽힌 상태. `eval "$(micromamba shell hook
--shell bash)"` 후 activate. 영구히 하려면 `micromamba shell init --shell bash
--root-prefix=~/.local/share/mamba` 한 번.

**배운 점**: 가이드에 "어디서", "어떤 환경에서"가 빠지면 첫 줄에서 막힌다.
`docs/howto/*.md`는 이제 "시작 전에" 절로 시작한다.

**증상 3**: `micromamba shell init --shell bash --root-prefix=~/.local/share/mamba` 실행 후
새 터미널에서 `hic` 환경이 안 보임.
**원인/해결**: root prefix는 **환경이 실제로 있는 곳**이어야 한다. `hic`는
`~/micromamba/envs/hic`에 있으므로 `micromamba shell init --shell bash --root-prefix=~/micromamba`.
(micromamba의 안내 메시지가 보여주는 기본값을 그대로 쓰면 안 된다 —
`micromamba env list`로 위치를 먼저 확인.)

---

## #14 PYTHIA 카드의 `Next:numberShowEvent = 0`이 무시되고 첫 이벤트가 통째로 출력됨

**증상**: WSL2에서 `m02_run_pythia.py --n-events 10` 실행 시 첫 이벤트의 Info / hard
process / complete event listing이 stdout에 찍힘. 시작 시 "changes only" 설정표에도
`Next:*` 항목이 없음 (0으로 바꿨으면 기본값 1과 달라 표에 나와야 함).

**원인**: `Print:quiet`은 **상위 스위치**다. `on`이든 `off`든 설정하는 순간 모든
`Init:show*`, `Next:show*`를 자기 기본값으로 되돌린다. 카드에서 `Print:quiet = off`가
`Next:*` 뒤에 있어서 방금 0으로 바꾼 값을 1로 되돌렸다. 한 줄씩 `readString`으로 넣어
값을 추적해 확인함 (PYTHIA 8.318: 75번 줄에서 0, 77번 줄 `Print:quiet` 뒤에 다시 1).

**해결**: `Print:quiet`을 `Next:*` **앞**으로 옮김. 카드에 이유를 주석으로 남김.

**배운 점**: PYTHIA 설정은 순서가 의미를 갖는 경우가 있다 (`Print:quiet`, `Tune:pp`처럼
다른 설정을 한꺼번에 바꾸는 스위치). 시작 시 출력되는 "changes only" 표가 카드의
의도와 맞는지 보는 것이 가장 싼 검사다.

---

## #15 PyROOT arm의 Tsallis fit: T = 56 MeV, χ²/ndf ≈ 10⁴ (히스토그램은 완전히 일치)

**증상**: WSL2에서 처음 실행한 3-arm 대조. PyROOT arm의 스칼라 5개와 히스토그램 4종
220 bins가 uproot arm과 일치(최대 상대 차이 1e-10; dN/dη 한 bin만 경계 입자 1개)하는데
Tsallis fit만 T = 0.0559 GeV (uproot 0.1482), n = 10.45, χ²/ndf = 10876.

**원인 (가설, 재실행으로 확인 예정)**: `SetParLimits(0, 0, 1e30)`. MINUIT은 범위가 있는
파라미터를 내부적으로 sin 변환해 다루는데, 범위가 10³⁰이면 시작값(첫 bin × 2)이 변환의
평평한 끝에 놓여 기울기가 ~0이 된다. C가 시작값(참값의 약 2배)에 얼어붙고 T와 n이 그
어긋남을 떠안음. scipy의 bounds는 이렇게 스텝을 왜곡하지 않아서 uproot arm은 정상이었다.
같은 데이터·같은 함수·같은 시작값에서 결과가 갈렸다는 것이 근거.

**해결**: C에는 범위를 두지 않음 (PyROOT, C++ 매크로 둘 다). T, n의 물리적 범위는 유지.

**배운 점**: 히스토그램 대조를 fit 대조와 분리해 둔 덕에 "계산은 같고 fit만 다르다"가 한눈에
보였다. MINUIT에 넓은 범위를 "안전장치"로 주면 오히려 fit을 망가뜨릴 수 있다 — 범위는
물리적으로 필요한 파라미터에만.

(같은 실행에서 C++ 매크로의 `m01_root_summary.json`은 첫 글자부터 JSON이 아니었음 —
원인 조사 중. `m01_compare_arms.py`가 그 지점에서 traceback으로 죽던 것은 FAIL로 보고하도록 수정.)

**#15 확인**: C 범위 제한을 뺀 뒤 C++ 매크로 fit = T 148.193 ± 0.66 MeV, n 7.4786, χ²/ndf 1.0847
→ uproot arm과 일치. 진단이 맞았음.

---

## #16 C++ 매크로가 끝에서 segfault, `m01_root_summary.json`이 0 바이트

**증상**: `[out] histograms -> ...` 직후 `*** Break *** segmentation violation`. 요약 JSON은
생성은 됐지만 비어 있음 → `m01_compare_arms.py`에서 "Expecting value: line 1 column 1".

**원인**: ROOT 객체 소유권. 입력 `TFile`을 연 **뒤에** 만든 `TH1`은 그 파일(gDirectory)에
소속된다. `fin->Close()`가 소속 히스토그램을 지우고, 그 뒤의 JSON 작성 코드가 해제된
메모리를 읽다가 죽었다. `std::ofstream`의 버퍼는 flush 전에 프로세스가 죽어 0 바이트.

**해결**: 히스토그램 생성 전에 `TH1::AddDirectory(kFALSE)` — 히스토그램을 파일에 소속시키지
않는다(쓰기는 `fout`이 열린 상태에서 `Write()`로 그대로 됨). 덤으로 `Fit` 옵션에 `0`을
넣어 batch에서 불필요한 기본 캔버스 `c1`이 생기지 않게 함.

**배운 점**: PyROOT/C++에서 "객체를 만든 순간 어느 디렉터리에 붙는가"는 Python 쪽
(uproot)에는 없는 함정이다. 요약 파일이 비어 있으면 쓰기 도중에 죽었다는 신호다.

**#16 확인**: 수정 후 매크로 정상 종료, `m01_root_summary.json` 생성. PyROOT arm은 스칼라·히스토그램·
fit 모두 uproot와 일치 (fit T 0.148193 vs 0.148193).

---

## #17 C++ 매크로의 dN/dη만 19 bins에서 어긋남 (최대 0.44 %)

**증상**: 3-arm 대조에서 C++ 매크로가 스칼라, P(N_ch), pT, m(μμ), Tsallis fit은 모두 일치하는데
dN/dη 히스토그램만 60 bins 중 19개가 다름(각각 0.5σ 이내). `compare_arms`가 "경계 입자
하나로 설명하기엔 너무 많다"로 FAIL 처리. 중앙 |η| < 0.5 스칼라는 정확히 일치.

**원인**: `px[i] * px[i]` — 분기 버퍼가 `Float_t`라 곱 자체가 float32로 계산된 뒤 double로
승격됨. 전방 영역에서 η = ½ ln((p+pz)/(p−pz))의 p − pz가 상쇄되어 float32 오차가 증폭 →
입자가 옆 bin으로 이동. 중앙에서는 상쇄가 없어서 스칼라는 맞았다. 오답노트 #12(numpy
float32)와 같은 계열의 실수가 C++ 쪽에 남아 있던 것.

**해결**: 곱하기 전에 `Double_t`로 승격 (`const Double_t dpx = px[i]` …). PyROOT arm은 #12 때
이미 double로 바꿨기 때문에 이 문제가 없었다.

**배운 점**: "같은 정밀도 규칙"은 언어마다 따로 지켜야 한다. bin별 대조가 없었다면 중앙
스칼라만 보고 일치한다고 결론냈을 것이다.

---

## #18 직접 만든 HepMC3 파일이 다시 읽히지 않음 / pyhepmc segfault

**증상 1**: `pyhepmc`로 쓴 파일을 읽으면 `ReaderAscii: too few vertices were parsed
(152 vs 159 expected)`, 이벤트 0개. 그런데 검사 스크립트는 "GLOBAL CHECKS PASSED"를 출력.
**증상 2**: `f.read().particles[0]`의 속성을 읽는 순간 segfault.

**원인 1**: PYTHIA 레코드 번호는 **시간 순서가 아니다**. ISR은 하드 산란에서 빔 쪽으로
**역방향 진화**하므로, 하드 과정 파톤(3번)의 엄마가 7번에 있다. HepMC3 ASCII reader는
입자가 생성 꼭짓점의 입력 입자들보다 뒤에 나와야 하는데, PYTHIA 순서대로 쓰면 앞선
참조(forward reference)가 생겨 파싱이 실패한다. (그 전 시도 — 엄마 *집합*으로 꼭짓점을
묶는 방식 — 은 HepMC의 "입자당 끝 꼭짓점 하나" 규칙과도 충돌했다.)
**원인 2**: pyhepmc에서 입자·꼭짓점은 GenEvent가 소유한다. 임시 이벤트가 사라지면
입자는 해제된 메모리를 가리킨다 (#16의 ROOT TH1 소유권과 같은 계열).
**원인 3 (검사의 결함)**: 이벤트 0개면 모든 "이벤트별" 검사가 공허하게 참이 된다.

**해결**: `hicpy.eventrecord.topological_order`로 엄마가 항상 먼저 오게 정렬해서 쓰고,
꼭짓점 규칙은 Pythia8ToHepMC3와 같은 "첫 엄마의 끝 꼭짓점"으로. 읽을 때는 이벤트 객체를
변수에 붙잡아 둔다. 검사 스크립트는 이벤트 0개면 FAIL.

**배운 점**: 레코드의 "번호"와 물리적 "순서"는 다르다 — 그게 backward evolution이다.
그리고 "모든 X에 대해 참"인 검사는 X가 비어 있으면 아무것도 말하지 않는다.

---

## #19 Module 1 분석을 PYTHIA 파일에 돌리면 Z fit이 빈 히스토그램에 "수렴"

**증상**: `m01_analysis_uproot.py --config config/analysis_m02_pythia.yaml`이 수정 없이 끝까지
돌지만 `Z peak m = 91.200 +- 1.3e10 GeV, chi2/ndf = 0.00` — converged = true. 그림 범례는
"toy MC".
**원인**: 최소 바이어스 PYTHIA에는 Z가 없다 (후보 0). curve_fit은 0인 bin들에 시작값
그대로 "수렴"하고, 공분산이 발산한다. 범례·스탬프 문구는 toy 전제로 하드코딩돼 있었다.
**해결**: 후보 20개 미만이면 fit을 시도하지 않고 사유를 기록 (`converged: false`,
`error: "not attempted: 0 candidates < 20"`). 범례와 스탬프는 config의 생성기 이름에서.
**배운 점**: "코드가 수정 없이 돈다"는 기준은 통과했지만, "돌았다"와 "의미 있는 결과를
냈다"는 다르다. 실패해야 할 fit은 실패를 보고해야 한다.

---

## #20 FastJet Python: "ClusterSequence has gone out of scope" / 고스트 seed를 못 넘김

**증상 1**: `cluster(...)[0][0].area()` → `FastJetError: you requested information about the
internal structure of a jet, but its associated ClusterSequence has gone out of scope`.
**원인**: 제트의 면적·구성 입자 정보는 ClusterSequence가 들고 있다. 결과 튜플에서 제트만
꺼내고 시퀀스를 버리면 Python이 시퀀스를 해제한다. #16(ROOT TH1), #18(pyhepmc)과 같은 계열 —
**C++ 객체의 수명은 Python 변수의 수명을 따른다.**
**해결**: `jets, cs = cluster(...)`로 시퀀스를 변수에 붙잡아 둔다.

**증상 2**: `GhostedAreaSpec.set_random_status([s1, s2])` → `TypeError: argument 2 of type
'std::vector<int>'`. PyPI `fastjet` SWIG 바인딩에 정수 벡터 래퍼(`vectori`)가 없음.
**결과**: 고스트 위치가 실행마다 다르다 → 제트 면적이 ~1e-3 수준에서 흔들리고, Module 4
그림은 바이트 단위로 재현되지 않는다 (숫자 결론에는 영향 없음). `hicpy.jets.area_definition`은
바인딩이 받아 주면 seed를 쓰고, 아니면 그냥 넘어간다.

---

## #21 `run_all_pythia.sh`가 중간에 멈추면서 기존 스캔 결과를 지움

**증상**: WSL2에서 실행 중 2차원 스캔 단계에서 `FileNotFoundError: data/raw/alice_pp13TeV_pt_table2.yaml`.
그 직전에 `rm -f results/tables/m02/scan/pt0_*.json`가 실행돼 커밋된 스캔 결과 20개가 지워졌고,
pT 비교는 데이터 없이 MC만으로 덮어써졌다.
**원인**: HEPData 원본(YAML)은 커밋하지 않는다(`.gitignore`). 클라우드 세션에 업로드한 표는 WSL2
디스크에는 없다. 스크립트는 필요한 입력을 **처음에** 확인하지 않고, 결과를 지운 **뒤에** 실패했다.
**해결**: 시작 시 preflight — 두 ALICE 표가 있고 sha256이 provenance JSON과 같은지 확인, 아니면
아무것도 실행·변경하지 않고 복사 명령을 출력. 단계 선택 (`bash scripts/run_all_pythia.sh compare scan m03 m04`)
으로 이미 끝난 생성을 다시 돌리지 않게. 지워진 파일은 `git checkout -- results/`로 복구.
**배운 점**: 결과를 지우는 단계는 그 결과를 다시 만들 수 있다는 것이 확인된 뒤에만.

---

## #22 WSL2에서 Module 5: `module 'pythia8' has no attribute 'LHAGrid1'`

**증상**: `bash scripts/run_all_pythia.sh m05` → `AttributeError: module 'pythia8' has no attribute 'LHAGrid1'`.
**원인**: conda-forge `pythia8`의 Python 바인딩은 이벤트 생성용 클래스만 노출하고 PDF 클래스
(`LHAGrid1`, `EPS09`, …)는 노출하지 않는다. 클라우드에서 쓴 PyPI `pythia8mc` 휠은 전부 노출한다.
**해결 (처음 안내, 틀림)**: ~~같은 환경에 `pip install pythia8mc`~~ — 모듈 이름은 달라도 데이터 디렉토리가
같아서 conda PYTHIA를 망가뜨린다 (#24).
**해결 (고침)**: pythia8mc는 별도 venv에: `python -m venv --system-site-packages .venv-pdf &&
.venv-pdf/bin/pip install pythia8mc`. `run_all_pythia.sh m05`가 이 venv를 쓴다.
`hicpy.pdfs.pythia_module()`은 PDF 클래스가 있는 모듈을 골라 쓴다 (생성은 그대로 conda PYTHIA).
**배운 점**: "같은 PYTHIA"라도 바인딩마다 노출하는 API가 다르다. import가 성공했다고 필요한 클래스가
있는 것은 아니다 — 필요한 속성으로 확인한다.

---

## #23 Glauber 계통오차: 모든 변형이 같은 방향으로 움직임 (σ_NN +와 −도)

**증상**: `analysis/m06_glauber.py` 첫 실행에서 R±, a±, σ_NN±, d_min 변형 8개가 전부 30–40 %
⟨N_part⟩를 +2–6 %, 70–80 %를 +3–15 % 올렸다. σ_NN을 올려도 내려도 같은 부호 — 물리일 수 없다.
**원인**: 기준(10k, seed 300)과 변형(각각 다른 seed)이 **독립 표본**이었다. 중심도 경계는 b의
percentile이라 그 자체가 통계 요동한다: 10k 표본 두 개의 40 % 경계가 10.01 fm vs 9.85 fm.
주변부에서 N_part(b)가 가파르기 때문에 0.1 fm는 ⟨N_part⟩ 3–13 %. 기준 표본 하나가 우연히 낮게
나오면 모든 변형이 "올라간" 것처럼 보인다. 독립 seed 두 개의 명목 표본끼리 비교해 확인했다
(30–40 %: 126.3 vs 130.3, 70–80 %: 14.7 vs 16.6).
**해결**: **같은 난수열(common random numbers)**: 기준과 모든 변형이 같은 seed를 쓴다. b가 먼저
뽑히므로 b는 완전히 같고, 핵자 위치도 거의 같은 난수에서 나온다 → 차이에 남는 것은 입력의 효과.
σ_NN ±0.6 mb가 N_coll을 ±0.8 %로 대칭으로 움직이는 것(N_coll ∝ σ_NN 기대와 일치)으로 확인.
독립 seed 표본 하나를 "stat" 행으로 남겨, 이전 방식의 잡음 크기를 함께 기록한다.
**배운 점**: 작은 계통 효과는 두 독립 표본의 차이로 재지 않는다 — 잡음이 효과보다 크면 부호까지
틀린다. 표본을 늘리거나(√N) 같은 난수를 쓴다(상관된 차이). 먼저 "명목 vs 명목"의 차이를 본다.


---

## #24 `pip install pythia8mc` 뒤 conda PYTHIA가 시작되지 않음: `in code 8.312 but in XML 8.318`

**증상**: #22대로 `hic` 환경에 `pip install pythia8mc` 후 m05는 됐지만, 그 다음 생성 단계
(`run_all_pythia.sh identified`)가 `PYTHIA rejected the card ...` /
`PYTHIA Abort from Pythia::checkVersion: unmatched version numbers : in code 8.312 but in XML 8.318`.
게다가 실행 스크립트는 메시지 없이 끝났다 (`set -e` + 로그 리다이렉트 — 이것도 고침, `logged()`).
**원인**: pythia8mc 휠은 Python 모듈뿐 아니라 `<환경>/share/Pythia8/`(xmldoc, pdfdata, … 534개 파일)도
설치한다. conda `pythia8`가 쓰는 것과 **같은 디렉토리** → conda 8.312의 XML 설정 파일이 8.318로 덮어써졌다.
PYTHIA는 시작할 때 코드와 XML의 버전이 같은지 확인하고, 다르면 멈춘다. 모듈 이름(`pythia8` vs
`pythia8mc`)이 다르다는 것만 보고 "공존한다"고 판단한 것이 잘못.
**해결**:
```bash
pip uninstall -y pythia8mc
micromamba install -y -n hic -c conda-forge --force-reinstall pythia8=8.312
python -m venv --system-site-packages .venv-pdf && .venv-pdf/bin/pip install pythia8mc
```
첫 줄이 덮어쓴 파일을 지우고, 둘째 줄이 conda 파일을 되살리고, 셋째 줄이 pythia8mc를 hic 밖(venv 안의
share/)에 둔다. venv는 `--system-site-packages`라 hic의 numpy·matplotlib을 그대로 본다.
`run_all_pythia.sh`는 이제 생성 단계 전에 PYTHIA가 시작되는지 확인하고, 안 되면 이 명령을 출력한다.
**배운 점**: 패키지가 공존하는지는 Python 모듈 이름이 아니라 **설치하는 파일 전체**로 판단한다
(`pip show -f <패키지>`). 휠이 `../../../share/...` 같은 경로를 가지면 환경 공용 디렉토리를 건드린다.

---

## #25 다중도 증가율이 표본마다 크게 다름 (rope Ξ: 1.56 → 1.10)

**증상**: 클라우드 10만 사건에서 rope의 Ξ/π 증가율(최고/최저 다중도 클래스 값의 비)이 1.56 ± 0.21. 같은 설정을
WSL2 100만 사건으로 돌리니 1.10 ± 0.05. rope 변형 20만 사건에서도 r0 1.0이 1.48, r0 1.5가 0.91처럼 단조롭지 않았다.
**원인**: 끝점 비는 두 클래스만 쓴다. 최고 다중도 클래스 I는 INEL>0의 0.92 %라 10만 사건에서 Ξ가 수십 개뿐이다.
표시된 통계 오차는 맞지만, 여러 설정·여러 비를 보면 2σ 요동은 흔하다 — 그런데 그 하나가 "rope가 Ξ 증가를 만든다"는
결론이 됐다.
**해결**: 모든 클래스에 a + b·ln⟨dN_ch/dη⟩를 맞추고 그 직선의 양 끝 값의 비를 증가율로 쓴다 (`fit_rise`).
데이터에도 같은 정의를 쓴다. 끝점 비는 참고로만 출력한다. 결론에 쓰는 숫자는 WSL2 100만 사건으로 확인한다.
**배운 점**: 여러 설정을 훑을 때는 가장 좋아 보이는 하나가 요동일 확률이 가장 높다. 통계를 다 쓰는 지표로 바꾸고,
가장 좋아 보이는 결과는 더 큰 표본으로 다시 확인한다.


---

## #26 Angantyr: 사건 가중치와 N_part·N_coll의 정의

**증상**: Module 7 첫 실행에서 Pb–Pb 같은 중심도 클래스의 ⟨b⟩가 Module 6 Glauber보다 8 % 작고(40–50 %: 9.58 vs
10.46 fm), ⟨N_coll⟩이 13–50 % 컸다. σ_PbPb 차이(3 %)로는 b가 1.5 %밖에 달라질 수 없다.
**원인 1 — 사건 가중치**: Angantyr는 충돌 변수 b를 가우스 분포에서 뽑고 그 보정을 **사건 가중치**에 싣는다
(PYTHIA 문서 HeavyIons: "the events produced will always be weighted"). 가중치를 무시하고 백분위 클래스와 평균을
만들면 중심 충돌이 과대 대표된다. → 처음에는 카드에 `HeavyIon:forceUnitWeight = on`을 넣었지만 이 설정은
PYTHIA 8.312(WSL2)에 없어 `init()`가 실패했다 (#27). 그래서 **분석이 가중치를 쓴다**: 백분위 경계는 누적 가중치로,
평균·비는 가중 평균·가중 합으로, 통계 오차는 유효 사건 수 (Σw)²/Σw²로. 검증: 같은 8.318에서 단위 가중치로
만든 결과와 비교 (module07 §1).
**원인 2 — 세는 방식**: `HIInfo.nCollTot()`은 **탄성** 하위충돌도 센다 (확인: nCollTot = ND + SDP + SDT + DD + CD + El).
`HIInfo.nPartProj()`는 탄성으로만 산란된 핵자도 센다 (nPartProj = nAbsProj + nDiffProj + nElProj). Glauber 관례는
비탄성: N_part = 흡수 + 회절로 상처 입은 핵자, N_coll = 비탄성 하위충돌 = Tot − El.
**배운 점**: 생성기가 주는 "N_part"는 이름이 같아도 정의가 다를 수 있다 — 구성 요소로 분해해 합이 맞는지 확인한다.
사건 생성기가 가중 사건을 내는지 처음부터 확인한다 (info.weight()의 분포).

---

## #27 WSL2(PYTHIA 8.312)에서 Angantyr `init()` 실패, 그리고 HIInfo가 버전마다 다름

**증상**: `bash scripts/run_all_pythia.sh m07` → pp는 되고 p–Pb에서 `RuntimeError: PYTHIA init() failed`. 카드가
`Print:quiet = on`이라 이유가 안 보였다.
**원인**: 클라우드(8.318)에서 만든 카드의 `HeavyIon:forceUnitWeight`가 8.312에는 없다. PYTHIA는 모르는 설정이
하나라도 있으면 `init()`를 거부한다 ("some user settings did not make sense"). PyPI에 `pythia8mc==8.312.1`이 있어서
클라우드 venv에서 같은 버전으로 재현하고 카드를 한 줄씩 읽혀 찾았다.
그 과정에서 `HIInfo`도 버전마다 다르다는 것이 드러났다: 8.312는 `nCollEL`(대문자), `glauberINEL` 없음, 그리고
`nCollTot`·`nCollND`가 **별도 사건으로 생성된 하위충돌만** 센다 (흡수적 전체는 `nCollNDTot`). 8.318은 `nCollEl`,
`glauberINEL`, 모든 하위충돌.
**해결**: 카드에서 `forceUnitWeight`를 빼고 분석이 가중치를 쓴다 (#26). N_part(흡수 + 회절)는 두 버전 같은 정의.
비탄성 N_coll과 σ_inel은 8.318에서만 기록 (8.312에서는 n/a). 8.312의 `nCollNDTot`도 하위충돌 수가 아니다
(Pb–Pb 0–1 %에서 238로 N_part 402보다 작음) → 8.312에서는 N_coll을 전혀 쓰지 않는다.
**배운 점**: 한 버전에서 만든 카드·코드는 다른 버전에서 바로 돌려 본다 — 같은 "PYTHIA 8.3"이어도 설정과 Python API가
다르다. 시험할 버전이 PyPI에 있으면 venv로 그 자리에서 재현할 수 있다.


---

## #28 Open Data 다운로드: 인증서 오류, 끊긴 전송, 그리고 반쯤 받은 파일을 분석함

**증상** (WSL2, `bash scripts/run_all_pythia.sh m08`):
1. `https://eospublic.cern.ch/...` → `curl: (60) self-signed certificate in certificate chain`.
2. `https://opendata.cern.ch/eos/...` → 155 MB(2.08 GB 중)에서 `SSL_read: unexpected eof` — 370 kB/s로 받다가 끊김.
3. 그런데 스크립트가 **반쯤 받은 파일을 "직접 받은 파일"로 간주**해 그 sha256으로 provenance JSON을 쓰고,
   분석 단계로 넘어가 uproot가 `expected Chunk of length 27079, received 0 bytes`로 죽었다.
**원인**: (1) eospublic의 HTTPS는 CERN Grid CA로 서명되어 일반 시스템 신뢰 목록에 없다. (2) 긴 전송이 중간에
끊기는 것은 흔하다 — 첫 스크립트는 다음 URL로 넘어갈 뿐 이어받지 않았다. (3) "파일이 있으면 된 것"이라는
판단 — 크기·형식을 확인하지 않았다. 클라우드에서는 프록시가 403과 74바이트 오류 본문을 주는데, 고친 첫 판은
그 74를 파일 크기로 받아들이기도 했다.
**해결**: `scripts/m08_fetch_cms_dimuon.sh`를 다시 씀 — 서버의 Content-Length(1 MB 미만·HTTP 오류는 거부)와
비교해 **완전할 때까지 이어받기**(최대 50회, HTTP 오류면 즉시 멈춤), 크기가 맞고 uproot로 `Events`가 열릴 때만
provenance를 쓴다. eospublic HTTPS는 쓰지 않는다 (TLS 검증을 끄지 않음), xrdcp는 마지막 대안. 실행 스크립트는 받기가
실패하면 분석하지 않고, 히스토그램 단계도 크기가 일치하는 검증된 provenance가 없으면 데이터 파일을 읽지 않는다.
**배운 점**: 다운로드의 "성공"은 종료 코드가 아니라 **크기와 형식**으로 확인한다. 실패 경로를 시험할 때 "기록을 남기지
않는가"까지 본다 — 잘못된 provenance는 없는 provenance보다 나쁘다.

---

## #29 가중 사건: 유효 표본이 1000개, 그리고 HardQCD의 낮은 pT-hat

**증상**: Module 9의 R_AA 곡선이 모든 모형에 공통으로 bin마다 들쭉날쭉했고, 고 pT v₂가 중심도에 따라 지그재그
(WSL2 400만 사건에서도). 가중 사건의 **유효 표본 수** n_eff = (Σw)²/Σw²를 재 보니 10만 사건 중 500–1100.
**원인 1**: pT-hat 편향 (pT-hat/10 GeV)⁴과 보정 가중치는 pT-hat 3과 30 GeV 사이 가중치를 10⁴배 벌린다. 드물게 고 pT
강입자를 내는 낮은 pT-hat 사건의 큰 가중치가 결과를 좌우.
**원인 2**: pT-hat 구간으로 바꾸자 3–5 GeV 구간의 단면적이 89 mb — 전체 비탄성(68 mb)보다 크다. HardQCD 2→2는 낮은 pT-hat에서
발산하고, 최소 바이어스에서 MPI가 하는 정칙화가 없다. 그 비물리적 구간이 6–9 GeV 수율의 13 %를 차지했다.
**원인 3**: 구간 가중치가 0 — `pythia.infoPython()`은 **부분 스냅샷**: `weight()`는 사건을 따라가지만 `sigmaGen()`,
`nAccepted()`는 호출한 순간 값(생성 전 0)에 고정. 생성 후에 다시 불러야 한다.
**해결**: pp 기준을 둘로 — **10 GeV/c 아래는 최소 바이어스**(SoftQCD:inelastic, 가중치 없음, MPI 포함), **위는 pT-hat 8 GeV 이상의
구간들**(각 구간 σ/N). 한 강입자는 손실 전 pT로 한 표본에서만 센다. 이음매 검사: 10–14 GeV/c 수율 0.0151 vs 0.0160 mb.
최소 바이어스에서는 고 pT 강입자가 MPI 2차 산란에서도 나오므로, 사건의 모든 나가는 parton(status 23, 33)을 기록하고 각
parton이 자기 방향으로 손실. 결과: 10–30 GeV n_eff 209 → 1465 (60만 사건), v₂가 중심도에 매끄러움.
**배운 점**: 가중 표본은 사건 수가 아니라 n_eff로 판단한다 — 출력에 늘 찍는다. 생성기의 "하드" 모드가 물리적인 영역을 확인한다
(구간 단면적이 전체보다 크면 그 영역은 쓰면 안 된다).

## #30 MUSIC/iSS 빌드: CMake 4가 `cmake_minimum_required` < 3.5를 거부

**증상** (WSL2 `hic`, conda-forge cmake 4.x): `bash scripts/run_all_pythia.sh m10` →
`CMake Error at CMakeLists.txt:1 (cmake_minimum_required): Compatibility with CMake < 3.5 has been removed from CMake.`
클라우드(cmake 3.28)에서는 경고만 나오고 빌드되었다.

**원인**: MUSIC·iSS의 CMakeLists.txt가 3.5보다 낮은 최소 버전을 적고 있고, CMake 4.0부터 그 호환 모드가 없어졌다.
환경 잠금 파일(`environment/hic_explicit_lock.txt`)의 cmake가 4.4.

**고침**: `scripts/m10_build_hydro.sh`가 `-DCMAKE_POLICY_VERSION_MINIMUM=3.5`를 넘긴다 (CMake가 오류 메시지에서 제안하는 방법;
3.x는 이 변수를 무시). 외부 코드는 고치지 않는다 — 고정 커밋 그대로. 클라우드에서 PyPI cmake 4.4.5로 실패를 재현하고 고친 뒤 빌드됨을 확인.

**교훈**: 외부 C++ 코드를 고정 커밋으로 받아도 **빌드 도구의 버전**은 고정되지 않는다. 클라우드와 WSL의 cmake 주 버전이 달랐다.

## #31 HEPData 받기: 브라우저 흉내 User-Agent와 Python urllib이 403

**증상** (클라우드, 2026-12): `https://www.hepdata.net/search/?...&format=json`이 HTTP 403과 "Just a moment..." HTML(Cloudflare
JavaScript 검사)을 돌려준다. `scripts/m02_fetch_hepdata.py`처럼 브라우저 User-Agent를 보내면 막히고, Python `urllib`은 어떤
User-Agent로도 막힌다. 아무 헤더도 바꾸지 않은 `curl`은 JSON과 YAML 묶음을 받는다.

**원인**: Cloudflare가 요청의 모양(TLS 지문, 헤더 조합)으로 자동 접근을 가른다. 11월에는 반대로 bare urllib이 막히고
브라우저 헤더가 통과했다 — 규칙이 바뀐다.

**고침**: `scripts/fetch_hepdata_records.py`는 curl의 기본 클라이언트로 받는다 (실패하면 그 메시지를 그대로 보여 준다).
받은 표가 맞는지는 클라이언트가 아니라 **내용**으로 확인한다: HEPData 기록의 arXiv 번호를 등록부와 대조하고, 표마다 sha256을
기록한다. ins1784041은 11월에 손으로 받은 파일과 sha256이 같았다.

**교훈**: 내려받기 방법은 바뀐다; 바뀌지 않아야 하는 것은 파일의 지문이다. 지문을 기록해 두었기 때문에 다른 방법으로 받은
파일이 같은 것임을 증명할 수 있었다.

## #32 Module 5: pythia8mc 8.312–8.317의 `LHAGrid1`에 Python 생성자가 없음

**증상** (새 클라우드 컨테이너, `pip install pythia8mc==8.312.1`): `tests/test_m05_pdfs.py`가
`TypeError: pythia8mc.LHAGrid1: No constructor defined!`로 실패. `hasattr(mod, "LHAGrid1")`은 True라서 기존 검사를 통과했다.

**원인**: PyPI 휠의 Python 바인딩이 버전마다 다르다. 8.313.0, 8.315.0, 8.317.2도 같은 오류이고, **8.318.3만** 생성자가 있다
(클라우드에서 하나씩 설치해 확인). 11월 Module 5는 8.318로 만들어졌다. 반면 사건 생성은 WSL conda와 같은 8.312로 맞춰야 한다.

**고침**: `hicpy.pdfs.pythia_module()`이 클래스의 존재가 아니라 **생성자 호출**을 시험한다 (없는 격자 이름으로 불러서 생성자 오류만
가려냄). 쓸 수 없으면 이유를 담은 ImportError → 테스트는 건너뛰고, 실행 스크립트는 `.venv-pdf`에 `pythia8mc==8.318.3`을 설치하라고
안내한다. CI는 사건 생성용(8.312.1)과 PDF용(8.318.3) 작업을 나눴다.

**교훈**: "속성이 있다"는 "쓸 수 있다"가 아니다. 버전에 따라 달라지는 기능은 실제로 불러 보는 것으로 검사한다.

## #33 SMASH 빌드: conda-forge의 Eigen 5를 SMASH-3.2가 "버전 .."으로 읽고 거부

**증상** (WSL2, `micromamba install -n hic -c conda-forge eigen` 뒤 `run_all_pythia.sh m10`):
`FAILED (exit 1): bash scripts/m10_build_smash.sh`, cmake 로그 끝에
`Eigen3 version .. found in .../envs/hic/include/eigen3, but at least version 3.0 is required ... Could NOT find Eigen3 (missing: EIGEN3_VERSION_OK)`.
그리고 실행 스크립트 전체가 멈춰서, SMASH와 상관없는 `freestream`·`freestream_bulk`도 돌지 않았다.

**원인**: SMASH-3.2의 `cmake/FindEigen3.cmake`는 `Eigen/src/Core/util/Macros.h`에서 `EIGEN_WORLD/MAJOR/MINOR_VERSION`을 읽는다.
Eigen 5.0(현재 conda-forge의 eigen)은 이 매크로를 `Eigen/Version`으로 옮겼다 → 세 값이 모두 비어 버전이 ".."이 된다
(Eigen 5.0.0 원본에서 확인, 같은 메시지를 클라우드에서 재현). 클라우드 빌드는 apt의 Eigen 3.4.0이라 문제가 없었다.
멈춘 것은 `logged`가 실패하면 `exit 1`로 단계 전체를 끝내기 때문 — "SMASH만 건너뛰기" 분기가 실행될 기회가 없었다.

**고침**:
- `scripts/m10_build_smash.sh`가 SMASH와 같은 방식으로 Eigen 버전을 읽어 **3.x인 것만** 쓴다. 없으면 Eigen 3.4.0 헤더
  (헤더만 있는 라이브러리)를 gitlab에서 `external/eigen-3.4.0`에 받는다 (sha256 확인). `-DEIGEN3_INCLUDE_DIR`로 넘기고, 쓴 버전을
  `external/hydro_versions.json`에 적는다. 주의: 경로를 `-D`로 넘기면 SMASH 모듈은 버전이 틀려도 멈추지 않으므로
  (캐시 분기는 REQUIRED를 검사하지 않음) 검사는 스크립트가 한다.
- ROOT/HepMC/Rivet 출력은 쓰지 않으므로 끈다 (`-DTRY_USE_ROOT=OFF` 등). env의 ROOT가 다른 C++ 표준으로 빌드된 경우를 피한다.
- `run_all_pythia.sh`의 m10 단계는 SMASH 빌드를 `logged` 밖에서 돌린다: 실패하면 로그 끝 8줄을 보이고 `smash`만 뺀다.

**교훈**: 의존성의 "최소 버전"만 적힌 검사는 큰 판올림에서 깨진다. 빌드에 쓰는 헤더 라이브러리도 버전을 고정해 기록한다.
