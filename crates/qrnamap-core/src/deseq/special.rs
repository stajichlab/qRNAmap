//! Special functions for the DESeq2 port, checked against R 4.5.3 (`tests/deseq_numeric.rs`).
//!
//! `lgamma` (`gammafn`, `lgammacor`, `chebyshev_eval`), `pnorm_upper` (`pnorm_both`, W. J. Cody's algorithm) and
//! `dnbinom_mu_log` (`dnbinom_mu`, `dbinom_raw`, `stirlerr`, `bd0`, after C. Loader's saddle-point method) follow R's
//! nmath C code (GPL >= 2, conveyed under GPL-3.0). `digamma` and `trigamma` use the recurrence and the asymptotic
//! series; `qf` inverts the regularized incomplete beta by bisection. Only the arguments DESeq2 needs are supported:
//! positive arguments for the gamma family; finite size for `dnbinom_mu_log`.

// Constants are R's, digit for digit; loops index like R's C code.
#![allow(clippy::excessive_precision, clippy::needless_range_loop)]

const M_LN_SQRT_2PI: f64 = 0.918_938_533_204_672_741_780_329_736_406; // log(sqrt(2*pi))
const M_LN_2PI: f64 = 1.837_877_066_409_345_483_560_659_472_811; // log(2*pi)
const M_1_SQRT_2PI: f64 = 0.398_942_280_401_432_677_939_946_059_934; // 1/sqrt(2*pi)
const M_SQRT_32: f64 = 5.656_854_249_492_380_195_206_754_896_838; // sqrt(32)

fn chebyshev_eval(x: f64, a: &[f64]) -> f64 {
    let twox = x * 2.0;
    let (mut b0, mut b1, mut b2) = (0.0, 0.0, 0.0);
    for &ai in a.iter().rev() {
        b2 = b1;
        b1 = b0;
        b0 = twox * b1 - b2 + ai;
    }
    (b0 - b2) * 0.5
}

const GAMCS: [f64; 22] = [
    0.857_119_559_098_933_142_192_006_239_994_2e-2,
    0.441_538_132_484_100_675_719_131_577_165_2e-2,
    0.568_504_368_159_936_337_863_266_458_878_9e-1,
    -0.421_983_539_641_856_050_101_250_018_662_4e-2,
    0.132_680_818_121_246_022_058_400_679_635_2e-2,
    -0.189_302_452_979_888_043_252_394_702_388_6e-3,
    0.360_692_532_744_124_525_657_808_221_722_5e-4,
    -0.605_676_190_446_086_421_848_554_829_036_5e-5,
    0.105_582_954_630_228_334_473_182_350_909_3e-5,
    -0.181_196_736_554_238_404_829_185_589_116_6e-6,
    0.311_772_496_471_532_227_779_025_459_316_9e-7,
    -0.535_421_963_901_968_714_087_408_102_434_7e-8,
    0.919_327_551_985_958_894_688_778_682_594_0e-9,
    -0.157_794_128_028_833_976_176_742_327_395_3e-9,
    0.270_798_062_293_495_454_326_654_043_308_9e-10,
    -0.464_681_865_382_573_014_408_166_105_893_3e-11,
    0.797_335_019_200_741_965_646_076_717_535_9e-12,
    -0.136_807_820_983_091_602_579_949_917_230_9e-12,
    0.234_731_948_656_380_065_723_347_177_168_8e-13,
    -0.402_743_261_494_906_693_276_657_053_469_9e-14,
    0.691_005_174_737_210_091_213_833_697_525_7e-15,
    -0.118_558_450_022_199_290_705_238_712_619_2e-15,
];

/// R's `gammafn` for 0 < x <= 10 (the only range `lgamma` uses it in).
fn gammafn_small(x: f64) -> f64 {
    let mut n = x as i64; // x > 0: truncation
    let y = x - n as f64;
    n -= 1;
    let mut value = chebyshev_eval(y * 2.0 - 1.0, &GAMCS) + 0.9375;
    if n == 0 {
        return value;
    }
    if n < 0 {
        // 0 < x < 1
        for i in 0..(-n) {
            value /= x + i as f64;
        }
        value
    } else {
        for i in 1..=n {
            value *= y + i as f64;
        }
        value
    }
}

const ALGMCS: [f64; 5] = [
    0.166_638_948_045_186_324_720_572_965_082_2e+0,
    -0.138_494_817_606_756_384_073_298_605_913_5e-4,
    0.981_082_564_692_472_942_615_717_154_748_7e-8,
    -0.180_912_947_557_249_419_426_330_626_671_9e-10,
    0.622_109_804_189_260_522_712_601_554_341_6e-13,
];

/// R's `lgammacor` (x >= 10): lgamma(x) - ((x - 0.5) * log(x) - x + log(sqrt(2 pi))).
fn lgammacor(x: f64) -> f64 {
    const XBIG: f64 = 94_906_265.624_251_56;
    if x < XBIG {
        let tmp = 10.0 / x;
        chebyshev_eval(tmp * tmp * 2.0 - 1.0, &ALGMCS) / x
    } else {
        1.0 / (x * 12.0)
    }
}

/// log Γ(x) for x > 0 (R's `lgammafn`). NaN for x <= 0 or NaN.
pub fn lgamma(x: f64) -> f64 {
    if x.is_nan() || x <= 0.0 {
        return f64::NAN;
    }
    if x < 1e-306 {
        return -x.ln();
    }
    if x <= 10.0 {
        return gammafn_small(x).abs().ln();
    }
    if x > 2.532_737_276_080_075_8e305 {
        return f64::INFINITY;
    }
    if x > 1e17 {
        x * (x.ln() - 1.0)
    } else if x > 4_934_720.0 {
        M_LN_SQRT_2PI + (x - 0.5) * x.ln() - x
    } else {
        M_LN_SQRT_2PI + (x - 0.5) * x.ln() - x + lgammacor(x)
    }
}

/// log Γ(1 + a), for a > -1 (R's `lgamma1p` is more accurate for |a| < 0.5; here log Γ(1 + a) directly, absolute
/// error about 1e-16, which is what `stirlerr` and `dnbinom_mu` need).
fn lgamma1p(a: f64) -> f64 {
    if a.abs() >= 0.5 {
        lgamma(a + 1.0)
    } else {
        gammafn_small(a + 1.0).ln()
    }
}

/// ψ(x) = d/dx log Γ(x), for x > 0. Recurrence up to x >= 10, then the asymptotic series.
pub fn digamma(x: f64) -> f64 {
    if x.is_nan() || x <= 0.0 {
        return f64::NAN;
    }
    let mut x = x;
    let mut acc = 0.0;
    while x < 10.0 {
        acc -= 1.0 / x;
        x += 1.0;
    }
    let z = 1.0 / (x * x);
    // Bernoulli terms B_2k / (2k): 1/12, -1/120, 1/252, -1/240, 1/132, -691/32760, 1/12
    let series = z
        * (1.0 / 12.0
            - z * (1.0 / 120.0 - z * (1.0 / 252.0 - z * (1.0 / 240.0 - z * (1.0 / 132.0 - z * (691.0 / 32760.0 - z / 12.0))))));
    acc + x.ln() - 0.5 / x - series
}

/// ψ'(x), for x > 0. Recurrence up to x >= 10, then the asymptotic series.
pub fn trigamma(x: f64) -> f64 {
    if x.is_nan() || x <= 0.0 {
        return f64::NAN;
    }
    let mut x = x;
    let mut acc = 0.0;
    while x < 10.0 {
        acc += 1.0 / (x * x);
        x += 1.0;
    }
    let z = 1.0 / (x * x);
    // 1/x + 1/(2x^2) + sum B_2k / x^(2k+1): B = 1/6, -1/30, 1/42, -1/30, 5/66, -691/2730, 7/6
    let series = z
        * (1.0 / 6.0
            - z * (1.0 / 30.0 - z * (1.0 / 42.0 - z * (1.0 / 30.0 - z * (5.0 / 66.0 - z * (691.0 / 2730.0 - z * 7.0 / 6.0))))));
    acc + 1.0 / x + 0.5 * z + series / x
}

/// P(Z > x) for a standard normal Z: R's `pnorm(x, lower.tail = FALSE)` (`pnorm_both`, upper tail, not log).
pub fn pnorm_upper(x: f64) -> f64 {
    const A: [f64; 5] = [2.235_252_035_460_683_928_7, 161.028_231_068_555_878_81, 1_067.689_485_460_370_958_2, 18_154.981_253_343_561_249, 0.065_682_337_918_207_449_113];
    const B: [f64; 4] = [47.202_581_904_688_241_87, 976.098_551_737_773_693_22, 10_260.932_208_618_978_205, 45_507.789_335_026_729_956];
    const C: [f64; 9] = [
        0.398_941_512_088_134_667_64,
        8.883_149_794_388_375_941_2,
        93.506_656_132_177_855_979,
        597.270_276_394_800_262_26,
        2_494.537_585_290_372_671_1,
        6_848.190_450_536_282_332_6,
        11_602.651_437_647_350_124,
        9_842.714_838_383_978_021_8,
        1.076_557_677_372_019_231_7e-8,
    ];
    const D: [f64; 8] = [
        22.266_688_044_328_115_691,
        235.387_901_782_624_998_61,
        1_519.377_599_407_554_805,
        6_485.558_298_266_760_755,
        18_615.571_640_885_098_091,
        34_900.952_721_145_977_266,
        38_912.003_286_093_271_411,
        19_685.429_676_859_990_727,
    ];
    const P: [f64; 6] = [0.215_898_534_057_956_99, 0.127_401_161_160_247_363_9, 0.022_235_277_870_649_807, 0.001_421_619_193_227_893_466, 2.911_287_495_116_879_2e-5, 0.023_073_441_764_940_173_03];
    const Q: [f64; 5] = [1.284_260_096_144_911_21, 0.468_238_212_480_865_118, 0.065_988_137_868_928_551_5, 0.003_782_396_332_027_582_44, 7.297_515_550_839_662_05e-5];
    if x.is_nan() {
        return x;
    }
    let eps = f64::EPSILON * 0.5;
    let y = x.abs();
    // do_del: cum = exp(-xsq^2/2) exp(-del/2) temp, ccum = 1 - cum; swap when x > 0. Returns the upper tail.
    let del_tail = |xx: f64, temp: f64| -> f64 {
        let xsq = (xx * 16.0).trunc() / 16.0;
        let del = (xx - xsq) * (xx + xsq);
        let cum = (-xsq * xsq * 0.5).exp() * (-del * 0.5).exp() * temp;
        let ccum = 1.0 - cum;
        if x > 0.0 {
            cum
        } else {
            ccum
        }
    };
    if y <= 0.674_489_75 {
        let (xnum, xden) = if y > eps {
            let xsq = x * x;
            let mut xnum = A[4] * xsq;
            let mut xden = xsq;
            for i in 0..3 {
                xnum = (xnum + A[i]) * xsq;
                xden = (xden + B[i]) * xsq;
            }
            (xnum, xden)
        } else {
            (0.0, 0.0)
        };
        let temp = x * (xnum + A[3]) / (xden + B[3]);
        0.5 - temp
    } else if y <= M_SQRT_32 {
        let mut xnum = C[8] * y;
        let mut xden = y;
        for i in 0..7 {
            xnum = (xnum + C[i]) * y;
            xden = (xden + D[i]) * y;
        }
        let temp = (xnum + C[7]) / (xden + D[7]);
        del_tail(y, temp)
    } else if -8.2924 < x && x < 38.4674 {
        let xsq = 1.0 / (x * x);
        let mut xnum = P[5] * xsq;
        let mut xden = xsq;
        for i in 0..4 {
            xnum = (xnum + P[i]) * xsq;
            xden = (xden + Q[i]) * xsq;
        }
        let mut temp = xsq * (xnum + P[4]) / (xden + Q[4]);
        temp = (M_1_SQRT_2PI - temp) / y;
        del_tail(x, temp)
    } else if x > 0.0 {
        0.0
    } else {
        1.0
    }
}

/// R's `stirlerr(n)` = log(n!) - log(sqrt(2 pi n) (n/e)^n), for n > 0.
fn stirlerr(n: f64) -> f64 {
    const S0: f64 = 0.083_333_333_333_333_333_333;
    const S1: f64 = 0.002_777_777_777_777_777_777_78;
    const S2: f64 = 0.000_793_650_793_650_793_650_793_65;
    const S3: f64 = 0.000_595_238_095_238_095_238_095_238;
    const S4: f64 = 0.000_841_750_841_750_841_750_841_750_8;
    const S5: f64 = 0.001_917_526_917_526_917_526_917_526_2;
    const S6: f64 = 0.006_410_256_410_256_410_256_410_256_1;
    const S7: f64 = 0.029_550_653_594_771_241_830_065_352;
    const S8: f64 = 0.179_644_372_368_830_573_164_938_50;
    const S9: f64 = 1.392_432_216_905_901_116_427_431_5;
    const S10: f64 = 13.402_864_044_168_391_994_478_957;
    const S11: f64 = 156.848_284_626_002_017_306_365_09;
    const S12: f64 = 2_193.103_333_333_333_333_333_333_3;
    const S13: f64 = 36_108.771_253_724_989_357_173_269;
    const S14: f64 = 691_472.268_851_313_067_108_394_98;
    const S15: f64 = 15_238_221.539_407_416_192_283_370;
    const S16: f64 = 382_900_751.391_414_141_414_141_41;
    const HALVES: [f64; 31] = [
        0.0,
        0.153_426_409_720_027_345_291_384_8,
        0.081_061_466_795_327_258_219_670_2,
        0.054_814_121_051_917_653_896_139_0,
        0.041_340_695_955_409_294_093_822_1,
        0.033_162_873_519_936_287_485_110_48,
        0.027_677_925_684_998_339_148_789_29,
        0.023_746_163_656_297_495_971_329_20,
        0.020_790_672_103_765_093_111_522_77,
        0.018_488_450_532_673_185_230_779_34,
        0.016_644_691_189_821_192_163_194_87,
        0.015_134_973_221_917_378_873_512_55,
        0.013_876_128_823_070_747_998_745_73,
        0.012_810_465_242_920_226_924_249_86,
        0.011_896_709_945_891_770_095_055_72,
        0.011_104_559_758_206_917_326_629_91,
        0.010_411_265_261_972_096_497_478_567,
        0.009_799_416_126_158_803_298_389_475,
        0.009_255_462_182_712_732_917_728_637,
        0.008_768_700_134_139_385_462_952_823,
        0.008_330_563_433_362_871_256_469_318,
        0.007_934_114_564_314_020_547_248_100,
        0.007_573_675_487_951_840_794_972_024,
        0.007_244_554_301_320_383_179_543_912,
        0.006_942_840_107_209_529_865_664_152,
        0.006_665_247_032_707_682_442_354_394,
        0.006_408_994_188_004_207_068_439_631,
        0.006_171_712_263_039_457_647_532_867,
        0.005_951_370_112_758_847_735_624_416,
        0.005_746_216_513_010_115_682_023_589,
        0.005_554_733_551_962_801_371_038_690,
    ];
    if n <= 23.5 {
        let nn = n + n;
        if n <= 15.0 && nn == nn.trunc() {
            return HALVES[nn as usize];
        }
        if n <= 5.25 {
            if n >= 1.0 {
                let l_n = n.ln();
                return lgamma(n) + n * (1.0 - l_n) + (l_n - M_LN_2PI) * 0.5;
            }
            return lgamma1p(n) - (n + 0.5) * n.ln() + n - M_LN_SQRT_2PI;
        }
        let nn = n * n;
        let r = if n > 12.8 {
            S0 - (S1 - (S2 - (S3 - (S4 - (S5 - S6 / nn) / nn) / nn) / nn) / nn) / nn
        } else if n > 12.3 {
            S0 - (S1 - (S2 - (S3 - (S4 - (S5 - (S6 - S7 / nn) / nn) / nn) / nn) / nn) / nn) / nn
        } else if n > 8.9 {
            S0 - (S1 - (S2 - (S3 - (S4 - (S5 - (S6 - (S7 - S8 / nn) / nn) / nn) / nn) / nn) / nn) / nn) / nn
        } else if n > 7.3 {
            S0 - (S1 - (S2 - (S3 - (S4 - (S5 - (S6 - (S7 - (S8 - (S9 - S10 / nn) / nn) / nn) / nn) / nn) / nn) / nn) / nn) / nn) / nn
        } else if n > 6.6 {
            S0 - (S1
                - (S2 - (S3 - (S4 - (S5 - (S6 - (S7 - (S8 - (S9 - (S10 - (S11 - S12 / nn) / nn) / nn) / nn) / nn) / nn) / nn) / nn) / nn) / nn)
                    / nn)
                / nn
        } else if n > 6.1 {
            S0 - (S1
                - (S2
                    - (S3
                        - (S4 - (S5 - (S6 - (S7 - (S8 - (S9 - (S10 - (S11 - (S12 - (S13 - S14 / nn) / nn) / nn) / nn) / nn) / nn) / nn) / nn) / nn) / nn)
                            / nn)
                        / nn)
                    / nn)
                / nn
        } else {
            S0 - (S1
                - (S2
                    - (S3
                        - (S4
                            - (S5
                                - (S6
                                    - (S7 - (S8 - (S9 - (S10 - (S11 - (S12 - (S13 - (S14 - (S15 - S16 / nn) / nn) / nn) / nn) / nn) / nn) / nn) / nn) / nn)
                                        / nn)
                                    / nn)
                                / nn)
                            / nn)
                        / nn)
                    / nn)
                / nn
        };
        r / n
    } else {
        let nn = n * n;
        let r = if n > 15.7e6 {
            S0
        } else if n > 6180.0 {
            S0 - S1 / nn
        } else if n > 205.0 {
            S0 - (S1 - S2 / nn) / nn
        } else if n > 86.0 {
            S0 - (S1 - (S2 - S3 / nn) / nn) / nn
        } else if n > 27.0 {
            S0 - (S1 - (S2 - (S3 - S4 / nn) / nn) / nn) / nn
        } else {
            S0 - (S1 - (S2 - (S3 - (S4 - S5 / nn) / nn) / nn) / nn) / nn
        };
        r / n
    }
}

/// R's `bd0(x, np)` = x log(x/np) + np - x, computed stably.
fn bd0(x: f64, np: f64) -> f64 {
    if !x.is_finite() || !np.is_finite() || np == 0.0 {
        return f64::NAN;
    }
    if (x - np).abs() < 0.1 * (x + np) {
        let d = x - np;
        let mut v = d / (x + np);
        if d != 0.0 && v == 0.0 {
            let x_ = x * 0.25;
            let n_ = np * 0.25;
            v = (x_ - n_) / (x_ + n_);
        }
        let mut s = d * 0.5 * v;
        if (s * 2.0).abs() < f64::MIN_POSITIVE {
            return s * 2.0;
        }
        let mut ej = x * v;
        v *= v;
        for j in 1..1000 {
            ej *= v;
            let s_ = s;
            s += ej / ((j * 2 + 1) as f64);
            if s == s_ {
                return s * 2.0;
            }
        }
    }
    let lg = if (x / np).is_finite() { (x / np).ln() } else { x.ln() - np.ln() };
    if x > np {
        x * (lg - 1.0) + np
    } else {
        x * lg + np - x
    }
}

/// log of R's `dbinom_raw(x, n, p, q)`.
fn dbinom_raw_log(x: f64, n: f64, p: f64, q: f64) -> f64 {
    if p == 0.0 {
        return if x == 0.0 { 0.0 } else { f64::NEG_INFINITY };
    }
    if q == 0.0 {
        return if x == n { 0.0 } else { f64::NEG_INFINITY };
    }
    if x == 0.0 {
        if n == 0.0 {
            return 0.0;
        }
        return if p > q { n * q.ln() } else { n * (-p).ln_1p() };
    }
    if x == n {
        return if p > q { n * (-q).ln_1p() } else { n * p.ln() };
    }
    if x < 0.0 || x > n {
        return f64::NEG_INFINITY;
    }
    let lc = stirlerr(n) - stirlerr(x) - stirlerr(n - x) - bd0(x, n * p) - bd0(n - x, n * q);
    let lf = M_LN_2PI + x.ln() + (-x / n).ln_1p();
    lc - 0.5 * lf
}

/// log of the negative binomial probability of `x` with `size` and mean `mu`: R's
/// `dnbinom(x, size = size, mu = mu, log = TRUE)` (`dnbinom_mu`). `x` is rounded to an integer; finite `size` only.
pub fn dnbinom_mu_log(x: f64, size: f64, mu: f64) -> f64 {
    if x.is_nan() || size.is_nan() || mu.is_nan() {
        return f64::NAN;
    }
    if mu < 0.0 || size < 0.0 || !size.is_finite() {
        return f64::NAN;
    }
    if x < 0.0 || !x.is_finite() {
        return f64::NEG_INFINITY;
    }
    if x == 0.0 && size == 0.0 {
        return 0.0;
    }
    let x = x.round();
    if x == 0.0 {
        return size * if size < mu { (size / (size + mu)).ln() } else { (-mu / (size + mu)).ln_1p() };
    }
    if x < 1e-10 * size {
        let p = if size < mu { (size / (1.0 + size / mu)).ln() } else { (mu / (1.0 + mu / size)).ln() };
        let xx2s = if x < f64::MAX.sqrt() { x * (x - 1.0) * 0.5 / size } else { x * (x * 0.5 / size) };
        return x * p - mu - lgamma1p(x) + xx2s.ln_1p();
    }
    let p = if x < size { (-x / (size + x)).ln_1p() } else { (size / (size + x)).ln() };
    p + dbinom_raw_log(size, x + size, size / (size + mu), mu / (size + mu))
}

/// Regularized incomplete beta I_x(a, b) by Lentz's continued fraction (with the symmetry for fast convergence).
fn pbeta(x: f64, a: f64, b: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    if x >= 1.0 {
        return 1.0;
    }
    let lbeta = lgamma(a) + lgamma(b) - lgamma(a + b);
    let front = (a * x.ln() + b * (-x).ln_1p() - lbeta).exp();
    if x < (a + 1.0) / (a + b + 2.0) {
        front * betacf(x, a, b) / a
    } else {
        1.0 - front * betacf(1.0 - x, b, a) / b
    }
}

fn betacf(x: f64, a: f64, b: f64) -> f64 {
    const TINY: f64 = 1e-300;
    let (qab, qap, qam) = (a + b, a + 1.0, a - 1.0);
    let mut c = 1.0;
    let mut d = 1.0 - qab * x / qap;
    if d.abs() < TINY {
        d = TINY;
    }
    d = 1.0 / d;
    let mut h = d;
    for m in 1..100_000 {
        let m = m as f64;
        let m2 = 2.0 * m;
        let aa = m * (b - m) * x / ((qam + m2) * (a + m2));
        d = 1.0 + aa * d;
        if d.abs() < TINY {
            d = TINY;
        }
        c = 1.0 + aa / c;
        if c.abs() < TINY {
            c = TINY;
        }
        d = 1.0 / d;
        h *= d * c;
        let aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
        d = 1.0 + aa * d;
        if d.abs() < TINY {
            d = TINY;
        }
        c = 1.0 + aa / c;
        if c.abs() < TINY {
            c = TINY;
        }
        d = 1.0 / d;
        let del = d * c;
        h *= del;
        if (del - 1.0).abs() < 1e-16 {
            break;
        }
    }
    h
}

/// The `p` quantile of the F distribution with `df1`, `df2` degrees of freedom (R's `qf(p, df1, df2)`, lower tail),
/// for 0 < p < 1 and positive degrees of freedom. As R does: F = (1 / y - 1) · df2 / df1 with y the (1 - p) quantile
/// of Beta(df2 / 2, df1 / 2), found by bisection on log y.
pub fn qf(p: f64, df1: f64, df2: f64) -> f64 {
    if !(p > 0.0 && p < 1.0 && df1 > 0.0 && df2 > 0.0) {
        return f64::NAN;
    }
    let (a, b, target) = (df2 / 2.0, df1 / 2.0, 1.0 - p);
    // I_y(a, b) rises with y; find y with I_y = target.
    let (mut lo, mut hi) = (-745.0f64, 0.0f64);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if mid == lo || mid == hi {
            break;
        }
        if pbeta(mid.exp(), a, b) < target {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let y = (0.5 * (lo + hi)).exp();
    (1.0 / y - 1.0) * (df2 / df1)
}
