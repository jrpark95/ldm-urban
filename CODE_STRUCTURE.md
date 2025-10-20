# SOPHIA GPU - 코드 구조 분석

## 개요
- **프로젝트명**: SOPHIA_gpu v2.0 (Smoothed Particle Hydrodynamics)
- **목적**: 입자 기반 유체역학 시뮬레이션 (GPU 가속)
- **주요 기법**: SPH (Smoothed Particle Hydrodynamics) + LDM-CFD 연동

---

## 메인 실행 흐름

### 1. 프로그램 시작점: `SOPHIA_gpu.cu`

```
main()
  ├─ read_solv_input()      // input/solv.txt 읽기 (솔버 설정)
  ├─ read_table()           // input/data.txt 읽기 (물성 테이블)
  └─ WCSPH()                // 솔버 선택 및 실행
```

**핵심 설정 파일**:
- `input/solv.txt`: 솔버 타입, 물리 모델, 시뮬레이션 파라미터
- `input/input.txt`: 초기 입자 데이터
- `input/data.txt`: 물성 테이블 데이터

---

## 2. WCSPH 솔버: `WCSPH.cuh`

```
WCSPH()
  ├─ GPU 초기화 및 속성 확인
  ├─ gpu_count_particle_numbers2()  // 입자 개수 카운트
  ├─ read_input(HP1)                // input.txt → HP1 (Host Particle 1)
  ├─ find_minmax()                  // 계산 영역 파악
  ├─ 셀(Cell) 분할 계산
  │   ├─ dcell = 1.1 × kappa × h0
  │   └─ NI, NJ, NK 계산 (x,y,z 방향 셀 개수)
  ├─ Multi-GPU P2P 활성화
  └─ pthread_create() → WCSPH_Calc()  // 각 GPU 별로 스레드 생성
```

**핵심 변수**:
- `HP1`: Host 전체 입자 배열
- `num_part`: 전체 입자 개수
- `dcell`: 셀 간격
- `NI, NJ, NK`: 각 축 방향 셀 개수

---

## 3. 메인 계산 루프: `WCSPH_Calc.cuh`

### 3.1 초기화 단계

```
WCSPH_Calc(tid)  // tid = GPU 번호
  ├─ CFD 데이터 읽기 (input/ansys_output_3D.txt 등)
  │   ├─ count_CFD_data()
  │   ├─ read_CFD_data_3D_2()
  │   └─ write_cfd_data() → dev_cfd (메시 생성)
  │
  ├─ 메시 초기화 (농도 계산용)
  │   └─ host_mesh, device_mesh 할당
  │
  ├─ GPU 메모리 할당
  │   ├─ dev_P1: 입자 기본 정보 (위치, 속도, 밀도 등)
  │   ├─ dev_P2: 입자 보조 정보 (초기값, 참조값)
  │   ├─ dev_P3: 입자 계산 정보 (힘, 시간미분값)
  │   ├─ g_idx, p_idx: NNPS 인덱싱 (Neighbor Particle Search)
  │   └─ dev_cfd: CFD 메시 데이터
  │
  ├─ 데이터 복사 (Host → Device)
  │   ├─ HP1 → DHP1 → dev_P1
  │   └─ 솔버 파라미터 → 상수 메모리
  │
  └─ CUB 라이브러리 초기화 (정렬, 최댓값 계산용)
```

### 3.2 시뮬레이션 메인 루프

```
while(time < time_end) {

  SOPHIA_LDM_CFD()  // 현재 활성화된 함수
    ├─ particle_releasing_Dispersion()     // 입자 방출
    ├─ KERNEL_clc_predictor_Dispersion()   // Predictor 단계
    ├─ KERNEL_time_update_CFD_3D()         // CFD 메시로부터 속도 보간
    └─ save_vtk_bin_single()               // VTK 파일 출력

  // 시간 업데이트
  time += dt
  count++

  // 모니터링 (매 freq_output/5 스텝마다)
  if((count % (freq_output/5)) == 0) {
    ├─ kernel_copy_max()      // 최댓값 복사
    ├─ CUB::DeviceReduce::Max()  // 최대 속도, 밀도, 힘 계산
    └─ printf("rho_max, u_max, ftotal_max")
  }
}
```

---

## 4. 핵심 데이터 구조

### 4.1 입자 구조체 (`class_Cuda_Particle_Array.cuh`)

#### `part1` - 기본 입자 정보
```c
struct part1 {
  // 입자 타입
  int_t i_type;          // 0:경계, 1:유체, 3:더미
  uint_t p_type;         // FLUID/BOUNDARY

  // 위치 및 속도
  Real x, y, z;          // 위치 [m]
  Real ux, uy, uz;       // 속도 [m/s]

  // 물리량
  Real m;                // 질량 [kg]
  Real h;                // 커널 거리
  Real rho;              // 밀도 [kg/m³]
  Real pres;             // 압력 [Pa]
  Real temp;             // 온도 [K]

  // 난류 모델
  Real k_turb, e_turb;   // 난류 운동에너지, 소산율

  // LDM/분산 전용
  Real xwind, ywind, zwind;  // 바람장
  Real kver, khor;           // 확산계수
  Real Sigvel;               // 난류 속도 스케일
  unsigned long long seed;   // 난수 시드
}
```

#### `part2` - 보조 정보
```c
struct part2 {
  Real x0, y0, z0;       // 초기 위치
  Real ux0, uy0, uz0;    // 초기 속도
  Real rho0, rho_ref;    // 초기/참조 밀도
}
```

#### `part3` - 계산값
```c
struct part3 {
  Real drho;                    // 밀도 시간미분
  Real ftotalx, ftotaly, ftotalz;  // 총 힘 [m/s²]
  Real vis_t;                   // 난류 점성
  Real dk_turb, de_turb;        // 난류 변수 시간미분
}
```

### 4.2 CFD 메시 구조체

#### `cfd_mesh`
```c
struct cfd_mesh {
  Real u, v, w;          // 속도 성분
  Real k_turb, e_turb;   // 난류 변수
  Real yplus;            // 무차원 벽면 거리
  int_t n;               // 데이터 개수
}
```

---

## 5. 핵심 커널 함수 (`functions_TIME.cuh`)

### 현재 사용 중인 커널

1. **`particle_releasing_Dispersion()`**
   - 시간에 따른 입자 방출

2. **`KERNEL_clc_predictor_Dispersion()`**
   - Predictor-Corrector 기법의 예측 단계

3. **`KERNEL_time_update_CFD_3D()`**
   - CFD 메시에서 입자로 속도 보간
   - 3D 선형 보간 사용
   - 난류 확산 적용

4. **`save_vtk_bin_single()`**
   - VTK 형식 바이너리 출력

---

## 6. 주요 파라미터 (`Parameters.cuh`)

```c
#define Wcsph      0        // 솔버 타입
#define FLUID      1        // 유체 입자
#define BOUNDARY   0        // 경계 입자

#define PI         3.141592653
#define h_coeff    1.5      // 커널 거리 계수

// 난류 모델 상수
#define C_mu       0.09     // k-ε 모델
#define C_e1       1.44
#define C_e2       1.92
#define sigma_k    1.0
#define sigma_e    1.3
```

---

## 7. 파일 역할 정리

### 메인 파일
- `SOPHIA_gpu.cu`: 프로그램 시작점
- `WCSPH.cuh`: 솔버 설정 및 GPU 초기화
- `WCSPH_Calc.cuh`: 메인 계산 루프

### 입력/출력
- `function_init.cuh`: 입력 파일 읽기
- `functions_OUTPUT.cuh`: VTK, 재시작 파일 출력

### 물리 계산
- `functions_TIME.cuh`: 시간 적분, CFD 연동 **← 가장 중요**
- `functions_INTERACTION.cuh`: 입자 간 상호작용
- `functions_TURB.cuh`: 난류 모델
- `functions_NNPS.cuh`: 주변 입자 검색

### 데이터 구조
- `class_Cuda_Particle_Array.cuh`: 입자 구조체 정의
- `Variable_Type.cuh`: 기본 타입 정의
- `Parameters.cuh`: 상수 및 매크로

---

## 8. 빠른 코드 이해를 위한 체크리스트

### 시뮬레이션 설정 변경 시
1. `input/solv.txt` 수정
   - 시뮬레이션 시간: `end-time`
   - 출력 빈도: `plot-output frequency`
   - 물리 모델 on/off

2. `input/input.txt` 수정
   - 초기 입자 위치/속도

### 코드 수정 시
1. **CFD 연동 로직**: `functions_TIME.cuh` → `KERNEL_time_update_CFD_3D()`
2. **입자 방출**: `functions_TIME.cuh` → `particle_releasing_Dispersion()`
3. **출력 변수 추가**: `functions_OUTPUT.cuh` → `save_vtk_bin_single()`

### 디버깅 시
1. `WCSPH_Calc.cuh:1313` - 최댓값 출력 확인
2. `WCSPH_Calc.cuh:1272` - 사용 중인 SOPHIA 함수 확인
3. `input/solv.txt:66` - 출력 변수 목록

---

## 9. 컴파일 및 실행

```bash
# 컴파일
make

# 실행 (단일 GPU)
./SOPHIA_gpu 1

# 실행 (멀티 GPU)
./SOPHIA_gpu 4
```

**출력**:
- `plotdata/*.vtk`: 시각화 파일 (ParaView로 열기)

---

## 현재 설정 요약 (`input/solv.txt`)

- **솔버**: WCSPH
- **차원**: 3D
- **시간 적분**: Predictor-Corrector
- **시간 스텝**: 0.0001초
- **종료 시간**: 30초
- **출력 빈도**: 500스텝마다
- **출력 변수**: Sigvel, k_turb, e_turb, velocity, i_type

**비활성화된 물리**:
- 압력/점성/중력/표면장력: 모두 NO
- 난류 모델: Laminar (층류)
- 경계력: NO

→ 순수 분산(Dispersion) 시뮬레이션 + CFD 바람장 연동
