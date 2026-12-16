//! Source-preserving OpenQASM 3 syntax (spec/v3.1.0, source/grammar).
//! Keep structure for executable scopes, and borrow expressions and opaque
//! statements from the input. Only the small constant subset is evaluated.
use std::ops::Range;

// The nesting limit is part of the result. Cache both a successful end
// position and a failed match, for a given depth at this input position.
type DurationMemo = std::rc::Rc<std::cell::Cell<Option<(usize, Option<usize>)>>>;

// qasm3Lexer.g4's ValidUnicode is narrower than char::is_alphabetic,
// which would also admit some combining marks and enclosed letters.
fn letter(c: char) -> bool {
    use unicode_general_category::{GeneralCategory::*, get_general_category};
    if c.is_ascii() {
        return c.is_ascii_alphabetic() || c == '_';
    }
    matches!(
        get_general_category(c),
        UppercaseLetter
            | LowercaseLetter
            | TitlecaseLetter
            | ModifierLetter
            | OtherLetter
            | LetterNumber
    )
}

pub(super) struct Statement<'a> {
    pub span: Range<usize>,
    pub kind: Kind<'a>,
    pub annotated: bool,
    pub single: bool,
}

pub(super) type Block<'a> = Vec<Statement<'a>>;

pub(super) enum Kind<'a> {
    Include(&'a str),
    Definition(Definition<'a>),
    NativeCcz,
    Subroutine(&'a str, Vec<Decl<'a>>, Block<'a>),
    Extern(&'a str),
    Branches(Vec<Block<'a>>),
    For(&'a str, Block<'a>),
    Declare(Decl<'a>, Option<Operand<'a>>),
    Alias(&'a str, &'a str),
    Constant(&'a str, &'a str, &'a str),
    Call(Call<'a>),
    TimedCall(Call<'a>),
    Reset(Operand<'a>),
    Measure {
        q: Operand<'a>,
        dest: Option<Operand<'a>>,
        // Return and compound assignment also read or transfer control.
        plain: bool,
    },
    Calibration(&'a str),
    Boxed(Block<'a>),
    OpaqueQuantum,
    GlobalPhase(&'a str),
    Fence,
}

impl<'a> Kind<'a> {
    pub fn binding(&self) -> Option<&'a str> {
        match self {
            Self::Declare(d, _) => Some(d.name),
            Self::Definition(def) => Some(def.name),
            Self::NativeCcz => Some("ccz"),
            Self::Constant(name, ..)
            | Self::Alias(name, _)
            | Self::Subroutine(name, ..)
            | Self::Extern(name) => Some(name),
            _ => None,
        }
    }
}

pub(super) struct Decl<'a> {
    pub name: &'a str,
    pub ty: &'a str,
    pub size: Option<&'a str>,
}

pub(super) struct Definition<'a> {
    pub name: &'a str,
    pub params: Vec<&'a str>,
    pub qubits: Vec<&'a str>,
    pub body: Block<'a>,
}

#[derive(Clone)]
pub(super) struct Operand<'a> {
    pub name: &'a str,
    pub indices: Vec<&'a str>,
}

#[derive(Clone)]
pub(super) struct Call<'a> {
    pub modifiers: Vec<(&'a str, Option<&'a str>)>,
    pub name: &'a str,
    pub params: Vec<&'a str>,
    pub operands: Vec<Operand<'a>>,
}

// As in the QASM 2 frontend, only recognize a user-supplied CCZ when
// the entire body implements it, including its phase under a control.
fn is_ccz(formals: &[&str], body: &[Statement<'_>]) -> bool {
    let [a, b, c] = formals else { return false };
    if a == b || a == c || b == c {
        return false;
    }
    let mut calls = Vec::new();
    for s in body {
        let Kind::Call(call) = &s.kind else {
            return false;
        };
        if s.annotated
            || !call.params.is_empty()
            || call
                .operands
                .iter()
                .any(|q| !q.indices.is_empty() || !formals.contains(&q.name))
        {
            return false;
        }
        calls.push(call);
    }
    let triple = |call: &Call| matches!(call.operands.as_slice(),[x,y,z] if x.name!=y.name && x.name!=z.name && y.name!=z.name);
    match calls.as_slice() {
        [z] => {
            z.name == "z"
                && triple(z)
                && matches!(
                    z.modifiers.as_slice(),
                    [("ctrl", Some("2"))] | [("ctrl", None), ("ctrl", None)]
                )
        }
        [h, ccx, last] if ccx.name == "ccx" && ccx.modifiers.is_empty() && triple(ccx) => {
            [h, last].iter().all(|g| {
                g.name == "h"
                    && g.modifiers.is_empty()
                    && matches!(g.operands.as_slice(),[q] if q.name==ccx.operands[2].name)
            })
        }
        _ => false,
    }
}

fn reserved(name: &str, v31: bool) -> bool {
    matches!(
        name,
        "OPENQASM"
            | "include"
            | "defcalgrammar"
            | "def"
            | "cal"
            | "defcal"
            | "gate"
            | "extern"
            | "box"
            | "let"
            | "break"
            | "continue"
            | "if"
            | "else"
            | "end"
            | "return"
            | "for"
            | "while"
            | "in"
            | "pragma"
            | "input"
            | "output"
            | "const"
            | "readonly"
            | "mutable"
            | "qreg"
            | "qubit"
            | "creg"
            | "bool"
            | "bit"
            | "int"
            | "uint"
            | "float"
            | "angle"
            | "complex"
            | "array"
            | "void"
            | "duration"
            | "stretch"
            | "gphase"
            | "inv"
            | "pow"
            | "ctrl"
            | "negctrl"
            | "durationof"
            | "delay"
            | "reset"
            | "measure"
            | "barrier"
            | "true"
            | "false"
            | "im"
    ) || (v31 && matches!(name, "switch" | "case" | "default"))
}

peg::parser! {
    pub(super) grammar qasm(v31: bool) for str {
        rule _ = quiet!{([' '|'\t'|'\r'|'\n'] / "//" line() / "/*" (!"*/" [_])* "*/")*}
        rule line() = [^'\r'|'\n']*
        rule letter() = [c if super::letter(c)]
        rule cont() = letter() / ['0'..='9']
        rule word() -> &'input str = $(letter() cont()*)
        rule id() -> &'input str = quiet!{s:word() {? (!reserved(s,v31)).then_some(s).ok_or("identifier") }} / expected!("identifier")
        rule kw(s: &'static str) = #{|input,pos| peg::ParseLiteral::parse_string_literal(input,pos,s)} !cont() _
        // VERSION_IDENTIFIER and ARBITRARY_STRING lexer modes skip just
        // whitespace between the keyword and its argument.
        rule prelude() = !cont() [' '|'\t'|'\r'|'\n']*
        rule hardware() -> &'input str = $("$" ['0'..='9']+)
        rule digits() = ['0'..='9'] ("_"? ['0'..='9'])*
        rule decimal() = (digits() ("." digits()?)? / "." digits()) (['e'|'E'] ['+'|'-']? digits())?
        rule literal() = quiet!{
            "0" ['x'|'X'] ['0'..='9'|'a'..='f'|'A'..='F'] ("_"? ['0'..='9'|'a'..='f'|'A'..='F'])*
            / "0" ['b'|'B'] ['0'|'1'] ("_"? ['0'|'1'])*
            / "0o" ['0'..='7'] ("_"? ['0'..='7'])*
            / decimal() ([' '|'\t']* ("im"/"dt"/"ns"/"us"/"µs"/"ms"/"s") !cont())?
            / "\"" ['0'|'1'] ("_"? ['0'|'1'])* "\""
            / ("true"/"false") !cont() / hardware()
        } / expected!("literal")
        rule string() -> &'input str = "\"" s:$([^'"'|'\r'|'\n'|'\t']+) "\"" {s}
            / "'" s:$([^'\''|'\r'|'\n'|'\t']+) "'" {s}
        rule limit(d: usize) = {? (d < 48).then_some(()).ok_or("shallower nesting") }
        rule new_version() = {? v31.then_some(()).ok_or("OPENQASM 3.1") }
        rule list<T>(item: rule<T>) -> Vec<T> = xs:(item() ++ (_ "," _)) (_ ",")? {xs}

        // Precedence doesn't affect recognition. Leave casts, functions, and
        // runtime arithmetic in source order, including ** (power) vs ^ (xor).
        rule expr(d: usize) -> &'input str = $(limit(d) term(d) (_ binary() _ term(d))*)
        rule binary() = "**"/"&&"/"||"/">>"/"<<"/"=="/"!="/"<="/">="/ "+" !"+" / ['*'|'/'|'%'|'-'|'>'|'<'|'&'|'^'|'|']
        rule term(d: usize) = (['~'|'!'|'-'] _)* atom(d) (_ index(d))*
        // Assignment, timed gate, declaration and expression statements can
        // share a prefix. Backtracking across a durationof block at every
        // level would reparse its nested statements exponentially often.
        #[cache]
        rule duration_memo() -> DurationMemo = { Default::default() }
        rule durationof(d: usize) = kw("durationof") "(" _ memo:duration_memo()
            result:(
                #{|_,pos| match memo.get() {
                    Some((depth,end)) if depth == d => peg::RuleResult::Matched(end.unwrap_or(pos),end),
                    _ => peg::RuleResult::Failed,
                }}
                / end:(scope(d+1) _ ")" p:position!() {p})? {memo.set(Some((d,end))); end}
            ) {? result.map(|_|()).ok_or("durationof scope") }
        rule atom(d: usize) = "(" _ expr(d+1) _ ")"
            / durationof(d)
            // The 3.1 math table defines pow(base, exponent), but the
            // lexer reserves pow for the one-argument gate modifier.
            / kw("pow") "(" _ expr(d+1) _ "," _ expr(d+1) _ ","? _ ")"
            / (scalar(d) / array(d)) _ "(" _ expr(d+1) _ ")"
            / id() (_ params(d))? / literal()
        rule params(d: usize) -> Vec<&'input str> = "(" _ xs:list(<expr(d+1)>)? _ ")" {xs.unwrap_or_default()}
        rule size(d: usize) -> &'input str = "[" _ e:expr(d+1) _ "]" {e}
        rule range(d: usize) = expr(d)? _ ":" _ expr(d)? (_ ":" _ expr(d))?
        rule set(d: usize) = "{" _ list(<expr(d)>) _ "}"
        rule item(d: usize) = expr(d) (_ ":" _ expr(d)? (_ ":" _ expr(d))?)? / ":" _ expr(d)? (_ ":" _ expr(d))?
        rule index(d: usize) -> &'input str = "[" _ s:$(set(d+1) / list(<item(d+1) {}>)) _ "]" {s}
        rule indexed(d: usize) -> Operand<'input> = name:id() indices:(_ i:index(d) {i})* {Operand{name,indices}}
        rule operand(d: usize) -> Operand<'input> = indexed(d) / name:hardware() {Operand{name,indices:vec![]}}
        pub rule alias() -> Vec<Operand<'input>> = _ ops:(operand(0) ++ (_ "++" _)) _ {ops}
        // In addition to aliases, the specification's "Array concatenation
        // and slicing" section permits ++ on the RHS of an array initializer
        // or assignment. It is not a general arithmetic or call operator.
        rule rhs(d: usize, concat: bool) =
            expr(d) !(_ "++")
            / ({? concat.then_some(()).ok_or("array concatenation") }) indexed(d) (_ "++" _ indexed(d))+
        // A measurement can initialize a declaration by itself, but may not
        // appear inside an array literal or as part of a larger expression.
        rule init(d: usize, concat: bool) = limit(d) ("{" _ list(<init(d+1,false) {}>) _ "}" / rhs(d,concat))
        rule measure(d: usize) -> Operand<'input> = kw("measure") q:operand(d) {q}

        rule scalar(d: usize) = limit(d) (
            ("bit"/"int"/"uint"/"float"/"angle") !cont() (_ size(d))?
            / ("bool"/"duration"/"stretch") !cont()
            / "complex" !cont() (_ "[" _ scalar(d+1) _ "]")?)
        rule array(d: usize) = kw("array") "[" _ scalar(d+1) _ "," _ list(<expr(d+1)>) _ "]"
        rule reference(d: usize) = (kw("readonly")/kw("mutable")) kw("array") "[" _ scalar(d+1) _ "," _
            ("#dim" _ "=" _ expr(d+1) / list(<expr(d+1)>)) _ "]"
        rule register(d: usize) -> Decl<'input> =
            ty:$("qubit") !cont() _ size:size(d)? _ name:id() {Decl{name,ty,size}}
            / ty:$("qreg"/"creg") !cont() _ name:id() size:(_ s:size(d) {s})? {Decl{name,ty,size}}
        rule classical(d: usize) -> Decl<'input> =
            ty:$("bit") !cont() _ size:size(d)? _ name:id() {Decl{name,ty,size}}
            / ty:$(scalar(d)/array(d)) _ name:id() {Decl{name,ty,size:None}}
        rule argument(d: usize) -> Decl<'input> =
            register(d) / ty:$(reference(d)) _ name:id() {Decl{name,ty,size:None}}
            / !kw("array") a:classical(d) {a}
        rule ret(d: usize) = "->" _ scalar(d)
        rule extern_arg(d: usize) = scalar(d) / reference(d) / kw("creg") size(d)?
        rule cal_body(d: usize) = limit(d) "{" (cal_body(d+1) / [^'{'|'}'])* "}"
        rule calibration(d: usize) -> Kind<'input> = kw("defcal") name:$("measure" !cont() / "reset" !cont() / "delay" !cont() / id()) _
                ("(" _ list(<$(argument(d) / expr(d))>)? _ ")" _)? list(<hardware() / id()>) _ ret(d)? _ cal_body(d) {Kind::Calibration(name)}

        rule modifier(d: usize) -> (&'input str,Option<&'input str>) =
            m:$("ctrl"/"negctrl"/"inv"/"pow") !cont() _ n:("(" _ e:expr(d) _ ")" _ {e})? "@" !letter() _
            {? (match m {"inv"=>n.is_none(),"pow"=>n.is_some(),_=>true}).then_some((m,n)).ok_or("valid gate modifier") }
        rule call(d: usize) -> Kind<'input> =
            modifiers:modifier(d)* name:id() _ args:params(d)? _ timing:size(d)? _
            operands:list(<operand(d)>) _ ";" {
                let call = Call{modifiers,name,params:args.unwrap_or_default(),operands};
                if timing.is_some() {Kind::TimedCall(call)} else {Kind::Call(call)}
            }
            / modifiers:modifier(d)* kw("gphase") args:params(d)? _ timing:size(d)? _ ops:list(<operand(d)>)? _ ";" {
                if timing.is_some() {
                    Kind::TimedCall(Call{modifiers,name:"gphase",params:args.unwrap_or_default(),operands:ops.unwrap_or_default()})
                }
                else if modifiers.is_empty() {
                    match (args.as_deref(), ops) {
                        (Some([a]), None) => Kind::GlobalPhase(a),
                        _ => Kind::OpaqueQuantum,
                    }
                } else {
                    Kind::Call(Call{modifiers,name:"gphase",params:args.unwrap_or_default(),operands:ops.unwrap_or_default()})
                }
            }

        rule scope(d: usize) -> Block<'input> = limit(d) "{" _ b:statements(d+1) "}" {b}
        rule body(d: usize) -> Block<'input> = scope(d) / !"{" s:statement(d+1) {let mut s=s; s.single=true; vec![s]}
        rule cond(d: usize) = "(" _ expr(d) _ ")" _
        rule case(d: usize) -> Block<'input> = (kw("case") list(<expr(d)>) _ / kw("default")) b:scope(d) _ {b}
        rule control(d: usize) -> Kind<'input> =
            kw("if") cond(d) a:body(d) b:(_ kw("else") s:body(d) {s})? {
                let mut blocks=vec![a]; blocks.extend(b); Kind::Branches(blocks)
            }
            / kw("while") cond(d) b:body(d) {Kind::Branches(vec![b])}
            / kw("for") scalar(d) _ name:id() _ kw("in") (set(d) / "[" _ range(d) _ "]" / expr(d)) _ b:body(d) {Kind::For(name,b)}
            / kw("switch") new_version() cond(d) "{" _ arms:case(d)* "}" {Kind::Branches(arms)}
            / kw("def") name:id() _ "(" _ args:list(<argument(d)>)? _ ")" _ ret(d)? _ b:scope(d) {Kind::Subroutine(name,args.unwrap_or_default(),b)}
        rule assign() = "**="/"<<="/">>="/['+'|'-'|'*'|'/'|'&'|'|'|'~'|'^'|'%']? "="
        rule simple(d: usize) -> Kind<'input> =
            "include" prelude() file:string() _ ";" {?
                (d == 0).then_some(Kind::Include(file)).ok_or("include at global scope")
            }
            / kw("gate") name:id() _ params:("(" _ p:list(<id()>)? _ ")" _ {p})?
                qubits:list(<id()>) _ body:scope(d) {?
                if d != 0 { return Err("gate declaration at global scope"); }
                Ok(if name=="ccz" && params.as_ref().is_none_or(Option::is_none) && is_ccz(&qubits,&body) {
                    Kind::NativeCcz
                } else {Kind::Definition(Definition{name,params:params.flatten().unwrap_or_default(),qubits,body})})
            }
            / kw("box") size(d)? _ b:scope(d) {Kind::Boxed(b)}
            / kw("cal") cal_body(d) {Kind::OpaqueQuantum}
            / c:calibration(d) {? (d == 0).then_some(c).ok_or("defcal at global scope") }
            / kw("const") ty:$(scalar(d)) _ name:id() _ "=" _ s:$(measure(d) / init(d,false)) _ ";" {Kind::Constant(name,ty,s)}
            / kw("let") name:id() _ "=" _ s:$(expr(d) (_ "++" _ expr(d))*) _ ";" {Kind::Alias(name,s)}
            / a:register(d) _ ";" {Kind::Declare(a,None)}
            / (kw("input")/kw("output")) a:classical(d) _ ";" {Kind::Declare(a,None)}
            / a:classical(d) _ m:("=" _ v:(q:measure(d) {Some(q)} / init(d,a.ty.starts_with("array")) {None}) _ {v})? ";" {
                Kind::Declare(a,m.flatten())
            }
            / kw("reset") q:operand(d) _ ";" {Kind::Reset(q)}
            / kw("return") q:measure(d) _ ";" {Kind::Measure{q,dest:None,plain:false}}
            / q:measure(d) _ c:("->" _ c:indexed(d) _ {c})? ";" {Kind::Measure{q,dest:c,plain:true}}
            / c:indexed(d) _ op:$(assign()) _ value:(q:measure(d) {Some(q)} / rhs(d,op=="=") {None}) _ ";" {
                match value {
                    Some(q) => Kind::Measure{q,dest:Some(c),plain:op=="="},
                    None => Kind::Fence,
                }
            }
            / kw("extern") name:id() _ "(" _ list(<extern_arg(d) {}>)? _ ")" (_ ret(d))? _ ";" {Kind::Extern(name)}
            / ("defcalgrammar" prelude() string()
              / (kw("delay") size(d) _ / kw("barrier")) list(<operand(d)>)?
              / kw("return") expr(d)?
              / kw("break") / kw("continue") / kw("end")
              ) _ ";" {Kind::Fence}
            / call(d)
            / expr(d) _ ";" {Kind::Fence}
        rule statement(d: usize) -> Statement<'input> =
            limit(d) start:position!() s:(
                "#"? "pragma" !cont() [' '|'\t']* [^'\r'|'\n'|' '|'\t'] line() {(Kind::Fence,false)}
                / new_version() b:scope(d) {(Kind::Branches(vec![b]),false)}
                / a:("@" word() line() _)* k:(control(d) / simple(d)) {(k,!a.is_empty())}
            ) end:position!() {Statement{span:start..end,kind:s.0,single:false,annotated:s.1}}
        rule statements(d: usize) -> Block<'input> = b:(s:statement(d) _ {s})* {b}
        rule prefix() = "\u{feff}"? _
        rule header() -> &'input str = "OPENQASM" prelude() s:$(['0'..='9']+ ("." ['0'..='9']+)?) _ ";" {s}
        // These scans only test for actual tokens outside comments or quoted
        // strings. A declaration, assignment, or expression statement can
        // follow any number of legacy qreg, creg, or gate statements.
        rule token() = (word() / string() / [_]) _
        // A directive's line or a calibration payload can contain arbitrary
        // text, including an apparent comment opener with no closing token.
        rule source_token() =
            ("#"? "pragma" !cont() line() / "@" word() line() / kw("cal") cal_body(0) / calibration(0)) _
            / token()
        pub rule has_durationof() = prefix() (!kw("durationof") source_token())* &kw("durationof")
            #{|input, _| peg::RuleResult::Matched(input.len(), ())}
        rule timing_constraint() = kw("durationof") / kw("box") "["
        pub rule observes_duration() = prefix() (!timing_constraint() source_token())* &timing_constraint()
            #{|input, _| peg::RuleResult::Matched(input.len(), ())}
        // Count labels even in calls that are left opaque, but ignore
        // calibration declarations, directive payloads and comments.
        pub rule hardware_count() -> usize = prefix()
            labels:((!hardware() source_token())* h:hardware() _ {h[1..].trim_start_matches('0')})*
            source_token()* {labels.into_iter().collect::<std::collections::HashSet<_>>().len()}
        pub rule hardware_operand() = prefix() (!hardware() token())* &hardware()
            #{|input, _| peg::RuleResult::Matched(input.len(), ())}
        rule expression_statement() = expr(0) _ ";"
        rule marker() =
            ("qubit"/"bit"/"input"/"output"/"const"/"let"/"defcalgrammar"/"defcal"/"def"/"cal"/"extern"
            /"pragma"/"for"/"while"/"switch"/"box"/"delay"/"int"/"uint"/"float"/"bool"/"complex"
            /"durationof"/"duration"/"stretch"/"angle"/"array"/"ctrl"/"inv"/"negctrl"/"pow"/"gphase"
            /"if"/"end"/"return"/"continue"/"break") !cont()
            / kw("include") !("\"qelib1.inc\"" / "'qelib1.inc'")
            / (kw("qreg") / kw("creg")) id() _ !("[" _ ['0'..='9']+ _ "]")
            / kw("measure") operand(0) _ ";"
            / "@" / "#" / "$" / "++" / "=" / "**" / ":" / [c if !c.is_ascii() && super::letter(c)]
            / (";" / "}" / "{") _ ("{" / expression_statement())
        // An unresolved gate in a headerless import can prevent a full
        // 2.0 parse. Skip only compatible imports and equality prefixes,
        // then look for independent 3.x markers (also inside the guard).
        rule compatible() = kw("include") !"\"stdgates.inc\"" "\"" [^'"']+ "\"" _
            / kw("if") "(" _ word() _ "==" _ ['0'..='9']+ _ ")" _
            / !marker() token()
        pub rule legacy_register() = prefix() (!("qreg"/"creg"/"opaque") token())*
            &("qreg"/"creg"/"opaque") #{|input, _| peg::RuleResult::Matched(input.len(), ())}
        pub rule legacy_imports() = prefix() (!("qreg"/"creg"/"opaque") compatible())*
            &("qreg"/"creg"/"opaque") compatible()* ![_]
        pub rule distinctive() = prefix() (
            "{" / expression_statement() / (!marker() token())* &marker()
        ) #{|input, _| peg::RuleResult::Matched(input.len(), ())}
        pub rule version() -> &'input str = prefix() s:header() #{|input, _| peg::RuleResult::Matched(input.len(), ())} {s}
        pub rule program() -> Block<'input> = prefix() header()? _ b:statements(0) {b}
    }
}
