use super::*;
use crate::qasm3::parse;

fn angle(s: &str, env: &Constants<'_>) -> Angle {
    eval(s, env)
        .unwrap_or_else(|| panic!("failed to fold {s}"))
        .angle()
        .unwrap()
}

#[test]
fn precedence_radices_and_signed_division() {
    let env = Constants::default();
    for (s, n) in [
        ("2 ** 3 ** 2", 512),
        ("-2**2", -4),
        ("(-2)**2", 4),
        ("-2*3**2", -18),
        ("16/4/2", 2),
        ("10-5-3", 2),
        ("1+2*3%4", 3),
        ("--7", 7),
        ("-15/4", -3),
        ("15/-4", -3),
        ("-15%4", -3),
        ("15%-4", 3),
        ("0xA0 + 0X0_E + 0o10 + 0b1_0 + 0B1 + 1_2", 197),
    ] {
        assert_eq!(integer(s, &env), Some(n), "{s}");
    }
    for (s, n, d) in [
        ("1/2", 0, 1),
        ("1/2.0", 1, 2),
        (".5", 1, 2),
        ("2.", 2, 1),
        ("2.0e-1", 1, 5),
        ("2E+1", 20, 1),
        ("1.2_5e-2", 1, 80),
        ("1.0/3", 1, 3),
        ("0.1+0.2", 3, 10),
    ] {
        assert_eq!(angle(s, &env), Angle::rational(n, d).unwrap(), "{s}");
    }
    for s in ["τ/6", "(1.0/3)*π", "pi/3", "tau/6"] {
        assert_eq!(angle(s, &env), Angle::pi_fraction(1, 3).unwrap(), "{s}");
    }
}

#[test]
fn integer_bindings_check_bounds_and_intermediates() {
    let mut env = Constants::default();
    for (name, ty, val) in [
        ("n", "uint[4]", "8"),
        ("a", "int[n]", "127"),
        ("b", "int[n]", "-128"),
        ("x", "uint[8]", "255"),
        ("y", "uint[8]", "1"),
        ("z", "uint[8]", "0"),
        ("small", "uint", "3"),
        ("neg", "int", "-4"),
    ] {
        env.insert(name, bind(ty, val, &env).unwrap());
    }
    for (s, n) in [
        ("a+b", -1),
        ("x-y", 254),
        ("x / n", 31),
        ("x%y", 0),
        ("small-1", 2),
        ("neg+1", -3),
    ] {
        assert_eq!(integer(s, &env), Some(n), "{s}");
    }
    for s in [
        "x+y", "z-y", "-y", "a+1", "-b", "b/-1", "a*2", "(x+y)-x", "x+b", "a**2", "n**2", "b%-1",
        "small+1", "neg-1",
    ] {
        assert!(eval(s, &env).is_none(), "{s}");
    }
    for (ty, val) in [
        ("int[8]", "128"),
        ("int[8]", "-129"),
        ("uint[4]", "16"),
        ("uint[8]", "-1"),
        ("int[0]", "0"),
        ("uint[65]", "1"),
        ("int", "1.0"),
        ("angle[0]", "pi"),
        ("angle[65]", "pi"),
        ("angle", "pi"),
        ("uint[8]", "uint[8](257)"),
        ("int[8]", "f()"),
        ("float[64]", "sin(pi)"),
    ] {
        assert!(bind(ty, val, &env).is_none(), "{ty} = {val}");
    }
}

#[test]
fn preserve_typed_float_rounding_and_uncertain_calls() {
    let mut env = Constants::default();
    for s in [
        "0.1",
        "pi/3",
        "(pi/3)*3",
        "1.0/3 - 1.0/3",
        "9007199254740993",
        "9007199254740993 * 1.0",
        "(1e20 + 1.0) - 1e20",
        "1e-400",
        "1e400",
        "float[64](1.0)",
        "f(1.0)",
        "theta",
        "pi + 1.0",
    ] {
        assert!(bind("float[64]", s, &env).is_none(), "{s}");
    }
    assert!(bind("float[32]", "16777217", &env).is_none());
    env.insert("small", bind("float[32]", "0.125", &env).unwrap());
    env.insert("large", bind("float[32]", "16777216", &env).unwrap());
    assert_eq!(angle("small*2", &env), Angle::rational(1, 4).unwrap());
    assert!(eval("large-16777217", &env).is_none());
    assert!(eval("large+1", &env).is_none());
    assert!(eval("large+small", &env).is_none());
    env.insert("p", bind("float [32 + 32]", "τ/8", &env).unwrap());
    env.insert("f", bind("float[64]", "1e20", &env).unwrap());
    assert_eq!(angle("p + p", &env), Angle::pi_fraction(1, 2).unwrap());
    for s in ["(f+1.0)-f", "f + 0.1", "p/3", "1.0/3 + p", "p + 1"] {
        assert!(eval(s, &env).is_none(), "{s}");
    }
}

#[test]
fn narrow_integer_arithmetic_matches_checked_reference() {
    for bits in 1..=5 {
        for signed in [false, true] {
            let ty = Some(IntType { signed, bits });
            let limit = 1_i64 << (bits - u32::from(signed));
            let range = (if signed { -limit } else { 0 })..limit;
            for a in range.clone() {
                for b in range.clone() {
                    for (op, n) in [("+", a + b), ("-", a - b), ("*", a * b)] {
                        let result = Value::Int(a, ty).binary(op, Value::Int(b, ty));
                        let actual = match result {
                            Some(Value::Int(n, t)) if t == ty => Some(n),
                            None => None,
                            _ => panic!("lost type information"),
                        };
                        assert_eq!(actual, range.contains(&n).then_some(n), "{a}{op}{b}");
                    }
                }
            }
        }
    }
}

#[test]
fn fixed_width_examples_from_the_standard() {
    let mut env = Constants::default();
    for (name, ty, value) in [
        ("a", "angle[4]", "7*(pi/8)"),
        ("b", "angle[4]", "pi/8"),
        ("c", "angle[4]", "5*(pi/4)"),
        ("two", "uint[4]", "2"),
        ("wide", "angle[6]", "a"),
        ("narrow", "angle[4]", "wide"),
    ] {
        env.insert(name, bind(ty, value, &env).unwrap());
    }
    for (s, n) in [
        ("a+b", 8),
        ("b-a", 10),
        ("a/two", 3),
        ("two*c", 4),
        ("c*two", 4),
        ("-b", 15),
        ("b+-b", 0),
        ("wide+b", 8),
        ("narrow", 7),
    ] {
        assert_eq!(angle(s, &env), Angle::pi_fraction(n, 8).unwrap(), "{s}");
    }
    assert_eq!(integer("c/b", &env), Some(10));
    assert!(bind("angle[3]", "a", &env).is_none());
    assert!(bind("angle[4]", "pi/3", &env).is_none());
    for s in ["two/c", "a * b", "a / 0", "a / (b-b)", "a * -2", "a + 1.0"] {
        assert!(eval(s, &env).is_none(), "{s}");
    }
}

#[test]
fn modular_tick_arithmetic_matches_wider_integer_reference() {
    for bits in 1..=64 {
        let modulus = 1u128 << bits;
        let fixed = |n: u128| Value::Fixed {
            bits,
            ticks: n as u64,
        };
        let check = |value: Option<Value>, expected: u128| {
            let Some(Value::Fixed { bits: n, ticks }) = value else {
                panic!("width {bits}")
            };
            assert_eq!(n, bits);
            assert_eq!(u128::from(ticks), expected % modulus);
        };
        for x in [0, 1, modulus / 2, modulus - 1] {
            check(fixed(x).negate(), modulus - x);
            for y in [1, modulus / 2, modulus - 1] {
                check(fixed(x).binary("+", fixed(y)), x + y);
                check(fixed(x).binary("-", fixed(y)), modulus + x - y);
                if let Ok(n) = i64::try_from(y) {
                    check(fixed(x).binary("*", Value::Int(n, None)), x * y);
                    check(fixed(x).binary("/", Value::Int(n, None)), x / y);
                }
            }
        }
    }
}

#[test]
fn builtin_shadowing_is_lexical_and_independent() {
    let env = Constants::default();
    let mut local = env.clone();
    for name in ["pi", "π", "tau", "τ"] {
        local.remove(name);
        assert!(eval(name, &local).is_none());
        assert!(eval(name, &env).is_some());
        local.insert(name, bind("float", "0.5", &local).unwrap());
        assert_eq!(angle(name, &local), Angle::rational(1, 2).unwrap());
    }
    assert!(!local.has_builtin_pi());
    assert!(env.has_builtin_pi());
}

#[test]
fn ambiguous_wire_indices_fence_neighboring_gates() {
    let p = parse(
        "const uint[2] a=3; const uint[2] b=1; qubit[5] q;
        x q[0]; z q[a+b]; x q[0];",
    )
    .unwrap();
    assert_eq!(p.regions().len(), 2);
}

#[test]
fn exceptional_and_runtime_expressions_remain_opaque() {
    let env = Constants::default();
    for s in [
        "2**-1",
        "0/0",
        "pi/0",
        "1.0/0",
        "0%0",
        "9223372036854775807 + 1",
        "1e9999999999999",
        "2**100000",
        "f()",
        "false",
        "q[0]",
        "1im",
        "2ns",
        "0 * measure q",
        "angle[16](pi)",
        "durationof({ x q; })",
        "x || y",
        "1 ^ 3",
    ] {
        assert!(eval(s, &env).is_none(), "{s}");
    }
    assert!(eval(&format!("{}1", "-".repeat(4096)), &env).is_none());
}
