#pragma once
#include <array>
#include <cstdint>

#if defined(__x86_64__) || defined(_M_X64)
#ifdef _MSC_VER
#include <intrin.h>
#else
#include <cpuid.h>
#endif
#elif defined(__aarch64__) || defined(_M_ARM64)
#if defined(__linux__)
#include <sys/auxv.h>
#include <asm/hwcap.h>
#elif defined(_WIN32)
#include <processthreadsapi.h>
#elif defined(__APPLE__)
#include <sys/sysctl.h>
#endif
#endif

namespace refresh
{
    // ============================================================
    // cpu_feature
    //
    // Each enumerator value is a bit index in cpu_feature_mask
    // (array<uint64_t, 4> = 256 bits total).
    //
    //   bits   0 .. 127  ->  words[0..1]  ->  x86 / x86_64 features
    //   bits 128 .. 255  ->  words[2..3]  ->  ARM / AArch64 features
    //
    // To add a new feature: pick the next free index in its range
    // and add the corresponding detection logic in detect_cpu_features().
    // ============================================================
    enum class cpu_feature : uint8_t {

        // ----------------------------------------------------------
        // x86 / x86_64  (bits 0 .. 127)
        // ----------------------------------------------------------

        // SSE family
        SSE = 0,
        SSE2 = 1,
        SSE3 = 2,
        SSSE3 = 3,
        SSE4_1 = 4,
        SSE4_2 = 5,

        // AVX family
        AVX = 6,
        AVX2 = 7,
        FMA = 8,   // Fused Multiply-Add (usually paired with AVX2)

        // Bit Manipulation
        BMI1 = 9,
        BMI2 = 10,

        // AVX-512 core subsets
        AVX512F = 11,   // Foundation - required by all AVX-512 extensions
        AVX512BW = 12,   // Byte and Word operations
        AVX512CD = 13,   // Conflict Detection
        AVX512DQ = 14,   // Doubleword and Quadword operations
        AVX512VL = 15,   // Vector Length extensions (128 / 256-bit contexts)

        // AVX-512 algorithmic extensions
        AVX512IFMA = 16,   // Integer Fused Multiply-Add (52-bit)
        AVX512VBMI = 17,   // Vector Byte Manipulation Instructions
        AVX512VBMI2 = 18,   // Vector Byte Manipulation Instructions 2
        AVX512VNNI = 19,   // Vector Neural Network Instructions (int8 dot product)
        AVX512BITALG = 20,   // Bit Algorithms (per-element POPCNT etc.)
        AVX512VPOPCNTDQ = 21,   // Vector Population Count (DQ granularity)
        AVX512VP2INTERSECT = 22,  // Pair Intersection
        AVX512BF16 = 23,   // BFloat16 conversion and dot product
        AVX512FP16 = 24,   // Full FP16 arithmetic (Sapphire Rapids and later)

        // AVX-512 legacy Xeon Phi extensions (mostly obsolete)
        AVX512PF = 25,   // Prefetch instructions (Knights Landing only)
        AVX512ER = 26,   // Exponential and Reciprocal (Knights Landing only)
        AVX512_4FMAPS = 27,   // 4-iteration FMA packed single (Knights Mill only)
        AVX512_4VNNIW = 28,   // 4-iteration VNNI word (Knights Mill only)

        // Miscellaneous x86 extensions
        POPCNT = 29,   // Population count instruction
        LZCNT = 30,   // Leading Zero Count (ABM)
        MOVBE = 31,   // Move with byte-swap
        F16C = 32,   // Half-precision <-> single-precision conversion
        RDRAND = 33,   // Hardware random number generator
        RDSEED = 34,   // Hardware random seed
        AES = 35,   // AES-NI acceleration
        SHA = 36,   // SHA-1 / SHA-256 acceleration
        CLMUL = 37,   // Carry-less multiplication (PCLMULQDQ)
        VAES = 38,   // Vector AES (AVX-width)
        VPCLMULQDQ = 39,   // Vector carry-less multiplication (AVX-width)
        GFNI = 40,   // Galois Field New Instructions
        AMX_TILE = 41,   // Advanced Matrix Extensions - tile register file
        AMX_INT8 = 42,   // AMX - INT8 tile dot product
        AMX_BF16 = 43,   // AMX - BF16 tile dot product

        // x86 bits 44 .. 127 reserved for future extensions

        // ----------------------------------------------------------
        // ARM / AArch64  (bits 128 .. 255)
        // ----------------------------------------------------------

        // NEON / Advanced SIMD baseline
        NEON = 128,   // NEON (AArch32 term; always present on AArch64)
        ASIMD = 129,   // Advanced SIMD (AArch64 SIMD baseline)
        ASIMD_HP = 130,   // Half-precision ASIMD arithmetic
        ASIMD_RDMA = 131,   // Rounding Double Multiply-Add
        DOTPROD = 132,   // ASIMD integer dot product (UDOT / SDOT)
        JSCVT = 133,   // JavaScript float-to-int conversion
        FCMA = 134,   // Floating-point complex multiply-accumulate
        FHMS = 135,   // Half-precision FMA (FMLAL / FMLSL)

        // SVE - Scalable Vector Extension
        SVE = 136,   // SVE (variable-length vectors)
        SVE2 = 137,   // SVE2 (adds integer ops, histograms, etc.)
        SVE_AES = 138,   // SVE AES instructions
        SVE_PMULL128 = 139,   // SVE 128-bit polynomial multiply (PMULLB / PMULLT)
        SVE_BITPERM = 140,   // SVE bit permutation instructions
        SVE_SHA3 = 141,   // SVE SHA-3 instructions
        SVE_SM4 = 142,   // SVE SM4 block cipher instructions

        // ARM cryptography and arithmetic
        CRC32 = 143,   // CRC32 / CRC32C instructions
        CRYPTO = 144,   // Crypto extension (AES + SHA on ARM)
        LSE = 145,   // Large System Extensions - atomic memory operations
        RDM = 146,   // Rounding Double Multiply (SQRDMLAH / SQRDMLSH)
        BF16_ARM = 147,   // BFloat16 support (FEAT_BF16)
        I8MM = 148,   // INT8 matrix multiply (FEAT_I8MM)
        F32MM = 149,   // FP32 matrix multiply (FEAT_F32MM, SVE only)
        F64MM = 150,   // FP64 matrix multiply (FEAT_F64MM, SVE only)
        SME = 151,   // Scalable Matrix Extension (FEAT_SME)

        // ARM bits 152 .. 255 reserved for future extensions

        COUNT = 152    // Sentinel - must remain <= 256
    };

    static_assert(static_cast<uint16_t>(cpu_feature::COUNT) <= 256,
        "Too many cpu_feature values - only 256 bits (array<uint64_t,4>) available");


    // ============================================================
    // cpu_feature_mask
    //
    // A bitmask over array<uint64_t, 4> (256 bits).
    // Each bit position corresponds to a cpu_feature enumerator value.
    // ============================================================
    struct cpu_feature_mask {
        std::array<uint64_t, 4> words{ 0, 0, 0, 0 };

        // Set a single feature bit.
        constexpr void set(cpu_feature f) {
            const auto bit = static_cast<uint8_t>(f);
            words[bit / 64] |= (1ULL << (bit % 64));
        }

        // Clear a single feature bit.
        void clear(cpu_feature f) {
            const auto bit = static_cast<uint8_t>(f);
            words[bit / 64] &= ~(1ULL << (bit % 64));
        }

        // Test whether a single feature bit is set.
        constexpr bool test(cpu_feature f) const {
            const auto bit = static_cast<uint8_t>(f);
            return (words[bit / 64] >> (bit % 64)) & 1ULL;
        }

        // Intersection: keep only bits present in both masks.
        // Use this to enforce the hw ceiling when the user lowers the feature set.
        cpu_feature_mask operator&(const cpu_feature_mask& o) const {
            return { { words[0] & o.words[0],
                      words[1] & o.words[1],
                      words[2] & o.words[2],
                      words[3] & o.words[3] } };
        }

        // Union: combine two feature sets.
        cpu_feature_mask operator|(const cpu_feature_mask& o) const {
            return { { words[0] | o.words[0],
                      words[1] | o.words[1],
                      words[2] | o.words[2],
                      words[3] | o.words[3] } };
        }

        bool operator==(const cpu_feature_mask&) const = default;

        // Returns true if every bit set in 'required' is also set in this mask.
        // Example: mask.has_all(make_mask(cpu_feature::AVX2, cpu_feature::BMI2))
        bool has_all(const cpu_feature_mask& required) const {
            return ((words[0] & required.words[0]) == required.words[0])
                && ((words[1] & required.words[1]) == required.words[1])
                && ((words[2] & required.words[2]) == required.words[2])
                && ((words[3] & required.words[3]) == required.words[3]);
        }

        // Returns true if at least one bit set in 'any' is also set in this mask.
        bool has_any(const cpu_feature_mask& any) const {
            return (words[0] & any.words[0])
                || (words[1] & any.words[1])
                || (words[2] & any.words[2])
                || (words[3] & any.words[3]);
        }

        bool empty() const {
            return words[0] == 0 && words[1] == 0
                && words[2] == 0 && words[3] == 0;
        }
    };

    // Convenience builder: make_mask(cpu_feature::AVX2, cpu_feature::BMI2, ...)
    template<typename... Fs>
    constexpr cpu_feature_mask make_mask(Fs... features) {
        cpu_feature_mask m;
        (m.set(features), ...);
        return m;
    }


    // ============================================================
    // x86 / x86_64 feature detection
    // ============================================================
#if defined(__x86_64__) || defined(_M_X64)

    namespace detail {

        struct cpuid_result { uint32_t eax, ebx, ecx, edx; };

        inline cpuid_result cpuid(uint32_t leaf, uint32_t subleaf = 0) {
            cpuid_result r{};
#ifdef _MSC_VER
            int info[4];
            __cpuidex(info, static_cast<int>(leaf), static_cast<int>(subleaf));
            r.eax = info[0]; r.ebx = info[1]; r.ecx = info[2]; r.edx = info[3];
#else
            __cpuid_count(leaf, subleaf, r.eax, r.ebx, r.ecx, r.edx);
#endif
            return r;
        }

        // Read XCR0 via the XGETBV instruction.
        //
        // XCR0 tells us which extended register states the OS saves and restores
        // on context switches.  Even when CPUID advertises AVX or AVX-512 support,
        // using those instructions will corrupt register state (or crash) if the OS
        // has not enabled the corresponding XCR0 bits.  Checking XCR0 is therefore
        // the correct way to detect AVX / AVX-512 availability in virtualised
        // environments and cloud VMs, where a hypervisor may expose CPUID bits
        // without actually supporting the full register save/restore protocol.
        inline uint64_t read_xcr0() {
#ifdef _MSC_VER
            return _xgetbv(0);
#else
            uint32_t eax, edx;
            __asm__ volatile("xgetbv" : "=a"(eax), "=d"(edx) : "c"(0));
            return (static_cast<uint64_t>(edx) << 32) | eax;
#endif
        }

        // XCR0 bit masks for OS-level register-state support.
        constexpr uint64_t XCR0_SSE = 0x02;    // bit 1  - XMM registers
        constexpr uint64_t XCR0_YMM = 0x04;    // bit 2  - YMM upper halves (AVX)
        constexpr uint64_t XCR0_AVX512 = 0xE0;    // bits 5,6,7 - opmask, ZMM_Hi256, Hi16_ZMM
        constexpr uint64_t XCR0_AMX = 0x60000; // bits 17,18  - XTILECFG, XTILEDATA

        // OS saves/restores YMM registers (required for AVX / AVX2 / FMA).
        inline bool os_supports_avx(uint64_t xcr0) {
            return (xcr0 & (XCR0_SSE | XCR0_YMM)) == (XCR0_SSE | XCR0_YMM);
        }

        // OS saves/restores ZMM registers (required for any AVX-512 subset).
        inline bool os_supports_avx512(uint64_t xcr0) {
            return os_supports_avx(xcr0)
                && (xcr0 & XCR0_AVX512) == XCR0_AVX512;
        }

        // OS saves/restores AMX tile registers (required for AMX).
        inline bool os_supports_amx(uint64_t xcr0) {
            return (xcr0 & XCR0_AMX) == XCR0_AMX;
        }

    } // namespace detail

    inline cpu_feature_mask detect_cpu_features() {
        cpu_feature_mask mask;

        // Highest supported standard CPUID leaf.
        const uint32_t max_leaf = detail::cpuid(0).eax;
        if (max_leaf < 1) return mask;

        // -----------------------------------------------------------------
        // CPUID leaf 1 - baseline features + XSAVE / XCR0
        // -----------------------------------------------------------------
        const auto l1 = detail::cpuid(1);

        // XSAVE (ECX[26]): CPU supports XSAVE/XRESTORE instructions.
        // OSXSAVE (ECX[27]): OS has enabled XSAVE and XGETBV is usable.
        // Both must be set before calling XGETBV.
        const bool xsave_cpu = (l1.ecx >> 26) & 1;
        const bool xsave_os = (l1.ecx >> 27) & 1;

        uint64_t xcr0 = 0;
        if (xsave_cpu && xsave_os)
            xcr0 = detail::read_xcr0();

        const bool os_avx = detail::os_supports_avx(xcr0);
        const bool os_avx512 = detail::os_supports_avx512(xcr0);
        const bool os_amx = detail::os_supports_amx(xcr0);

        // EDX - leaf 1
        if ((l1.edx >> 25) & 1) mask.set(cpu_feature::SSE);
        if ((l1.edx >> 26) & 1) mask.set(cpu_feature::SSE2);

        // ECX - leaf 1
        if ((l1.ecx >> 0) & 1) mask.set(cpu_feature::SSE3);
        if ((l1.ecx >> 9) & 1) mask.set(cpu_feature::SSSE3);
        if ((l1.ecx >> 19) & 1) mask.set(cpu_feature::SSE4_1);
        if ((l1.ecx >> 20) & 1) mask.set(cpu_feature::SSE4_2);
        if ((l1.ecx >> 23) & 1) mask.set(cpu_feature::POPCNT);
        if ((l1.ecx >> 25) & 1) mask.set(cpu_feature::AES);
        if ((l1.ecx >> 1) & 1) mask.set(cpu_feature::CLMUL);
        if ((l1.ecx >> 29) & 1) mask.set(cpu_feature::F16C);
        if ((l1.ecx >> 30) & 1) mask.set(cpu_feature::RDRAND);
        if ((l1.ecx >> 22) & 1) mask.set(cpu_feature::MOVBE);

        // AVX and FMA require OS YMM support (XCR0[1:2]).
        if (((l1.ecx >> 28) & 1) && os_avx) {
            mask.set(cpu_feature::AVX);
            if ((l1.ecx >> 12) & 1) mask.set(cpu_feature::FMA);
        }

        if (max_leaf < 7) return mask;

        // -----------------------------------------------------------------
        // CPUID leaf 7, subleaf 0 - extended features
        // -----------------------------------------------------------------
        const auto l7 = detail::cpuid(7, 0);

        // EBX
        if ((l7.ebx >> 3) & 1) mask.set(cpu_feature::BMI1);
        if ((l7.ebx >> 8) & 1) mask.set(cpu_feature::BMI2);
        if ((l7.ebx >> 18) & 1) mask.set(cpu_feature::RDSEED);
        if ((l7.ebx >> 29) & 1) mask.set(cpu_feature::SHA);

        // AVX2 requires OS YMM support.
        if (((l7.ebx >> 5) & 1) && os_avx)
            mask.set(cpu_feature::AVX2);

        // All AVX-512 subsets require OS ZMM support (XCR0[5:7]).
        if (os_avx512) {
            // EBX - core AVX-512
            if ((l7.ebx >> 16) & 1) mask.set(cpu_feature::AVX512F);
            if ((l7.ebx >> 17) & 1) mask.set(cpu_feature::AVX512DQ);
            if ((l7.ebx >> 26) & 1) mask.set(cpu_feature::AVX512PF);
            if ((l7.ebx >> 27) & 1) mask.set(cpu_feature::AVX512ER);
            if ((l7.ebx >> 28) & 1) mask.set(cpu_feature::AVX512CD);
            if ((l7.ebx >> 30) & 1) mask.set(cpu_feature::AVX512BW);
            if ((l7.ebx >> 31) & 1) mask.set(cpu_feature::AVX512VL);

            // ECX - AVX-512 extensions
            if ((l7.ecx >> 1) & 1) mask.set(cpu_feature::AVX512VBMI);
            if ((l7.ecx >> 6) & 1) mask.set(cpu_feature::AVX512VBMI2);
            if ((l7.ecx >> 8) & 1) mask.set(cpu_feature::GFNI);
            if ((l7.ecx >> 9) & 1) mask.set(cpu_feature::VAES);
            if ((l7.ecx >> 10) & 1) mask.set(cpu_feature::VPCLMULQDQ);
            if ((l7.ecx >> 11) & 1) mask.set(cpu_feature::AVX512VNNI);
            if ((l7.ecx >> 12) & 1) mask.set(cpu_feature::AVX512BITALG);
            if ((l7.ecx >> 14) & 1) mask.set(cpu_feature::AVX512VPOPCNTDQ);
            if ((l7.ecx >> 22) & 1) mask.set(cpu_feature::AVX512IFMA);

            // EDX - AVX-512 extensions
            if ((l7.edx >> 2) & 1) mask.set(cpu_feature::AVX512_4VNNIW);
            if ((l7.edx >> 3) & 1) mask.set(cpu_feature::AVX512_4FMAPS);
            if ((l7.edx >> 8) & 1) mask.set(cpu_feature::AVX512VP2INTERSECT);
            if ((l7.edx >> 23) & 1) mask.set(cpu_feature::AVX512FP16);
        }

        // -----------------------------------------------------------------
        // CPUID leaf 7, subleaf 1 - AVX-512 BF16 and AMX
        // -----------------------------------------------------------------
        {
            const auto l7s1 = detail::cpuid(7, 1);

            // AVX512BF16 still requires ZMM OS support.
            if (os_avx512 && ((l7s1.eax >> 5) & 1))
                mask.set(cpu_feature::AVX512BF16);

            // AMX requires dedicated XCR0 bits 17 and 18 set by the OS.
            if (os_amx) {
                if ((l7s1.edx >> 22) & 1) mask.set(cpu_feature::AMX_BF16);
                if ((l7s1.edx >> 24) & 1) mask.set(cpu_feature::AMX_TILE);
                if ((l7s1.edx >> 25) & 1) mask.set(cpu_feature::AMX_INT8);
            }
        }

        // -----------------------------------------------------------------
        // CPUID leaf 0x80000001 - extended AMD / Intel flags (LZCNT)
        // -----------------------------------------------------------------
        {
            const auto lext = detail::cpuid(0x80000001);
            if ((lext.ecx >> 5) & 1) mask.set(cpu_feature::LZCNT);
        }

        return mask;
    }


    // ============================================================
    // ARM / AArch64 feature detection
    // ============================================================
#elif defined(__aarch64__) || defined(_M_ARM64)

// Direct reads of ID_AA64ISAR* system registers require ring-0.
// In userspace we rely on OS-provided capability vectors:
//   Linux   - getauxval(AT_HWCAP / AT_HWCAP2)
//   Windows - IsProcessorFeaturePresent()
//   macOS   - sysctlbyname("hw.optional.arm.*")
// (headers for these are included at file scope, above namespace refresh)

    inline cpu_feature_mask detect_cpu_features() {
        cpu_feature_mask mask;

#if defined(__linux__)
        const unsigned long hwcap = getauxval(AT_HWCAP);
        const unsigned long hwcap2 = getauxval(AT_HWCAP2);

        // AT_HWCAP
        if (hwcap & HWCAP_ASIMD) {
            mask.set(cpu_feature::NEON);
            mask.set(cpu_feature::ASIMD);
        }
        if (hwcap & HWCAP_AES)       mask.set(cpu_feature::CRYPTO);
        if (hwcap & HWCAP_CRC32)     mask.set(cpu_feature::CRC32);
        if (hwcap & HWCAP_ATOMICS)   mask.set(cpu_feature::LSE);
        if (hwcap & HWCAP_FPHP)      mask.set(cpu_feature::ASIMD_HP);
        if (hwcap & HWCAP_ASIMDHP)   mask.set(cpu_feature::ASIMD_HP);
        if (hwcap & HWCAP_ASIMDRDM)  mask.set(cpu_feature::ASIMD_RDMA);
        if (hwcap & HWCAP_JSCVT)     mask.set(cpu_feature::JSCVT);
        if (hwcap & HWCAP_FCMA)      mask.set(cpu_feature::FCMA);
        if (hwcap & HWCAP_SHA3)      mask.set(cpu_feature::SVE_SHA3);
        if (hwcap & HWCAP_SM4)       mask.set(cpu_feature::SVE_SM4);
        if (hwcap & HWCAP_ASIMDDP)   mask.set(cpu_feature::DOTPROD);
        if (hwcap & HWCAP_SVE)       mask.set(cpu_feature::SVE);

        // AT_HWCAP2 - guarded with #ifdef for older kernel headers
#ifdef HWCAP2_SVE2
        if (hwcap2 & HWCAP2_SVE2)        mask.set(cpu_feature::SVE2);
#endif
#ifdef HWCAP2_SVEAES
        if (hwcap2 & HWCAP2_SVEAES)      mask.set(cpu_feature::SVE_AES);
#endif
#ifdef HWCAP2_SVEPMULL
        if (hwcap2 & HWCAP2_SVEPMULL)    mask.set(cpu_feature::SVE_PMULL128);
#endif
#ifdef HWCAP2_SVEBITPERM
        if (hwcap2 & HWCAP2_SVEBITPERM)  mask.set(cpu_feature::SVE_BITPERM);
#endif
#ifdef HWCAP2_BF16
        if (hwcap2 & HWCAP2_BF16)        mask.set(cpu_feature::BF16_ARM);
#endif
#ifdef HWCAP2_I8MM
        if (hwcap2 & HWCAP2_I8MM)        mask.set(cpu_feature::I8MM);
#endif
#ifdef HWCAP2_F32MM
        if (hwcap2 & HWCAP2_F32MM)       mask.set(cpu_feature::F32MM);
#endif
#ifdef HWCAP2_F64MM
        if (hwcap2 & HWCAP2_F64MM)       mask.set(cpu_feature::F64MM);
#endif
#ifdef HWCAP2_SME
        if (hwcap2 & HWCAP2_SME)         mask.set(cpu_feature::SME);
#endif

#elif defined(_WIN32)
        // Windows on ARM - limited detection via IsProcessorFeaturePresent.
        // AArch64 baseline always includes NEON / ASIMD.
        mask.set(cpu_feature::NEON);
        mask.set(cpu_feature::ASIMD);
        if (IsProcessorFeaturePresent(PF_ARM_V8_CRC32_INSTRUCTIONS_AVAILABLE))
            mask.set(cpu_feature::CRC32);
        if (IsProcessorFeaturePresent(PF_ARM_V8_CRYPTO_INSTRUCTIONS_AVAILABLE))
            mask.set(cpu_feature::CRYPTO);
        if (IsProcessorFeaturePresent(PF_ARM_V81_ATOMIC_INSTRUCTIONS_AVAILABLE))
            mask.set(cpu_feature::LSE);
        if (IsProcessorFeaturePresent(PF_ARM_SVE_INSTRUCTIONS_AVAILABLE))
            mask.set(cpu_feature::SVE);

#elif defined(__APPLE__)
        // macOS on Apple Silicon - sysctlbyname gives per-feature granularity.
        // AArch64 baseline always includes NEON / ASIMD.
        auto sysctl_bool = [](const char* name) -> bool {
            int val = 0;
            size_t sz = sizeof(val);
            return sysctlbyname(name, &val, &sz, nullptr, 0) == 0 && val != 0;
            };
        mask.set(cpu_feature::NEON);
        mask.set(cpu_feature::ASIMD);
        if (sysctl_bool("hw.optional.arm.FEAT_DotProd")) mask.set(cpu_feature::DOTPROD);
        if (sysctl_bool("hw.optional.arm.FEAT_BF16"))    mask.set(cpu_feature::BF16_ARM);
        if (sysctl_bool("hw.optional.arm.FEAT_I8MM"))    mask.set(cpu_feature::I8MM);
        if (sysctl_bool("hw.optional.arm.FEAT_SME"))     mask.set(cpu_feature::SME);
        if (sysctl_bool("hw.optional.arm.FEAT_SVE"))     mask.set(cpu_feature::SVE);
        if (sysctl_bool("hw.optional.arm.FEAT_SVE2"))    mask.set(cpu_feature::SVE2);
#endif

        return mask;
    }
#endif // architecture
}
