# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using Test
using DoubleFloats: Double64
using SteadyWaterWaves
using SteadyWaterWaves: lagrangian_map, lagrangian_wave, gerstner_wave, LagrangianSolver, GerstnerSolver
import WaterWaveBase

# Independent SymPy and mpmath checks of Clamond (2007), sections 6–8 and
# Appendix A, and Buldakov et al. (2006), section 5. Values were evaluated
# at 65 decimal digits with a second 50-digit field calculation. Use k=g=ρ=1
# in the zero transport frame. The interior record has X=π/3 at t=0.
# Both tuples of integrals are ordered I, K, V, S_xx, F.
const _LAG_REFERENCE = (
    (model=:G, kd="inf", epsilon="0.20000000000000000000000000000000000",
     speed="1.0000000000000000000000000000000000", crest="0.22000000000000000000000000000000000",
     drift="0", passage="0",
     alpha="1.1583303535240588621354547419058363", beta="-0.50000000000000000000000000000000000",
     z="-0.43137204616989168413663301252567353", pressure="0.055985542653537162295277462877555683",
     velocity=("0.048627953830108315863366987474326466", "0.11113280232746111598124028081266865"),
     acceleration=("0.11113280232746111598124028081266865", "-0.048627953830108315863366987474326466"),
     jacobian="0.98528482235314230713617904919354157", curl="0.029869896121435494616195523652490165",
     delta="0",
     integrated=("0", "0.0098000000000000000000000000000000000",
                 "0.0098000000000000000000000000000000000", "0.0098000000000000000000000000000000000",
                 "0.0098000000000000000000000000000000000"),
     formal=("0", "0.0098000000000000000000000000000000000",
                 "0.0098000000000000000000000000000000000", "0.0098000000000000000000000000000000000",
                 "0.0098000000000000000000000000000000000")),
    (model=:G, kd="inf", epsilon="0.50000000000000000000000000000000000",
     speed="1.0000000000000000000000000000000000", crest="0.62500000000000000000000000000000000",
     drift="0", passage="0",
     alpha="1.3426011091452737448552060930690488", beta="-0.50000000000000000000000000000000000",
     z="-0.30639534823261762532383942861543333", pressure="0.11458958191381266487560104265474927",
     velocity=("0.068604651767382374676160571384566665", "0.29540355794867599870099163197588120"),
     acceleration=("0.29540355794867599870099163197588120", "-0.068604651767382374676160571384566665"),
     jacobian="0.90803013970713941960111905745963478", curl="0.20257006077468523937726647528953284",
     delta="0",
     integrated=("0", "0.054687500000000000000000000000000000",
                 "0.054687500000000000000000000000000000", "0.054687500000000000000000000000000000",
                 "0.054687500000000000000000000000000000"),
     formal=("0", "0.054687500000000000000000000000000000",
                 "0.054687500000000000000000000000000000", "0.054687500000000000000000000000000000",
                 "0.054687500000000000000000000000000000")),
    (model=:G, kd="inf", epsilon="0.90000000000000000000000000000000000",
     speed="1.0000000000000000000000000000000000", crest="1.3050000000000000000000000000000000",
     drift="0", passage="0",
     alpha="1.5929413012508860115022124569239560", beta="-0.50000000000000000000000000000000000",
     z="-0.10708745736500515915693885780726230", pressure="0.13690371630942898108924826910812935",
     velocity=("-0.012087457365005159156938857807262301", "0.54574375005428826534799799583078835"),
     acceleration=("0.54574375005428826534799799583078835", "0.012087457365005159156938857807262301"),
     jacobian="0.70201765265113171950762574616921670", curl="0.84893120913285884588893825916380709",
     delta="0",
     integrated=("0", "0.12048750000000000000000000000000000",
                 "0.12048750000000000000000000000000000", "0.12048750000000000000000000000000000",
                 "0.12048750000000000000000000000000000"),
     formal=("0", "0.12048750000000000000000000000000000",
                 "0.12048750000000000000000000000000000", "0.12048750000000000000000000000000000",
                 "0.12048750000000000000000000000000000")),
    (model=:C7, kd="inf", epsilon="0.20000000000000000000000000000000000",
     speed="1.0202040000000000000000000000000000", crest="0.22114808888888888888888888888888889",
     drift="0.040900658496000000000000000000000000", passage="0.26241758362772568268696143871490111",
     alpha="1.1713591646293750573465964469211017", beta="-0.50000000000000000000000000000000000",
     z="-0.45878000737684327890515071440132380", pressure="0.054997458345705922151565007228873546",
     velocity=("0.061426938184578129242727988485177138", "0.10755385005277525904285956806958892"),
     acceleration=("0.11022249397739338896840963469758087", "-0.046904833155807369803838263914387589"),
     jacobian="1.0000110868926514930889428446951961", curl="-0.000015848327272525137931334785195866669",
     delta="0",
     integrated=("0.019551717904049520752502140000045178", "0.0099715835076863172254653379834364879",
                 "0.0097717112486096954927688340192043896", "0.010574599379738340634528922170960285",
                 "0.010580692105198428493517876345526120"),
     formal=("0.019553333333333333333333333333333333", "0.0099746666666666666666666666666666667",
                 "0.0097746666666666666666666666666666667", "0.010574666666666666666666666666666667",
                 "0.010584666666666666666666666666666667")),
    (model=:C7, kd="inf", epsilon="0.35000000000000000000000000000000000",
     speed="1.0632406728515625000000000000000000", crest="0.42359284904513888888888888888888889",
     drift="0.13301588402932334518432617187500000", passage="0.89845321066181354546550525572557151",
     alpha="1.2707555033116097762425214988460728", beta="-0.50000000000000000000000000000000000",
     z="-0.45967563480125655304895641991249824", pressure="0.082367086859249684709258464835746702",
     velocity=("0.097042242189107433845351295046183253", "0.17946349844119554173853813201337615"),
     acceleration=("0.19518423264052843383704768955836647", "-0.056263237285135281751446285295445557"),
     jacobian="1.0008534121714165772378267653081995", curl="-0.0012645198146087963156269700174712054",
     delta="0",
     integrated=("0.055915849499047946261706790431745829", "0.029596639508552762027086738725224972",
                 "0.027715009581944476495163761319288408", "0.035432786049681497219305444306252565",
                 "0.035397865350566502727138866462460961"),
     formal=("0.056158035481770833333333333333333333", "0.029897353190104166666666666666666667",
                 "0.028021571940104166666666666666666667", "0.035524696940104166666666666666666667",
                 "0.035811925944010416666666666666666667")),
    (model=:B5, kd="inf", epsilon="0.20000000000000000000000000000000000",
     speed="1.0198937423453034694348069241259167", crest="0.22111796061390090446514312140058530",
     drift="0.040234669697619389923921177746188345", passage="0.25805087968007960197500908068312102",
     alpha="1.1569725059197483245021887113723919", beta="-0.50000000000000000000000000000000000",
     z="-0.44562512647344383685884384468365458", pressure="0.055600502455515502346629619836390135",
     velocity=("0.062232366111899849772151910559180440", "0.10893543608404298928170984779114187"),
     acceleration=("0.11155412022622203555391230609499321", "-0.047430994345668796382759477905709266"),
     jacobian="1.0000000000000000000000000000000000", curl="0.00036936833358380249881970935521195692",
     delta="0.19170002826544915339179109980271736",
     integrated=("0.019428660924829315532509825699948940", "0.0099653355515320706671848514301593447",
                 "0.0097716133287629601790740121144338820", "0.010433265370311774920247436048762589",
                 "0.010561045139500872599860039471040849"),
     formal=("0.019600000000000000000000000000000000", "0.010000000000000000000000000000000000",
                 "0.0098000000000000000000000000000000000", "0.010600000000000000000000000000000000",
                 "0.010600000000000000000000000000000000")),
    (model=:B5, kd="inf", epsilon="0.35000000000000000000000000000000000",
     speed="1.0560127004125091872230179128297534", crest="0.42151274376722238692304332941374437",
     drift="0.11603191836035353385871120809371366", passage="0.77560101070787917580246186927655216",
     alpha="1.2374737800265344555702446533517991", beta="-0.50000000000000000000000000000000000",
     z="-0.41874559128309113418936641090173891", pressure="0.085251407172865954698004694003207362",
     velocity=("0.10219177120210443109564135207972261", "0.18677699025037321488236137369495213"),
     acceleration=("0.19999471004167122887359561985724858", "-0.060725487385948781633482749400721231"),
     jacobian="1.0000000000000000000000000000000000", curl="0.0071067216347084916709172600334562699",
     delta="0.30445573594768180268697029401855923",
     integrated=("0.053479303820841058264717167174017965", "0.029344961061665114707829585140878710",
                 "0.027886266305412303641930573718248384", "0.031637286302398212237567657422902211",
                 "0.034208147657694283673862255471492032"),
     formal=("0.057498437500000000000000000000000000", "0.030625000000000000000000000000000000",
                 "0.028749218750000000000000000000000000", "0.036252343750000000000000000000000000",
                 "0.036252343750000000000000000000000000")),
    (model=:C3irr, kd="0.78539816339744830961566084581987572", epsilon="0.15707963267948966192313216916397514",
     speed="0.83338362419541035698246284761185662", crest="0.21328774592482011860978577474881551",
     drift="0.013824068820916055642244531652249096", passage="0.10598276297483866213200106579218442",
     alpha="1.2159932660323894376066318095034437", beta="-0.39269908169872415480783042290993786",
     z="-0.37183047199685407430687880742342563", pressure="0.044406249248619764983683096630844029",
     velocity=("0.031545352569272634935442220342224540", "0.065978758791303764858522571653530990"),
     acceleration=("0.13699813636132082171908549485241131", "0.018490257684383049046492487743104020"),
     jacobian="1.0010784675653117874767137466093121", curl="0.0017064645125430045530690946844199756",
     delta="0",
     integrated=("-0.000078736536040769608470859731652845987", "0.0056697569687210312006287224945278182",
                 "0.0054654754151886369691885301643983612", "0.014297381231168118696141891151927790",
                 "0.0076559760098785621847229053737772983"),
     formal=("0", "0.0061685027506808491367715568749225945",
                 "0.0061685027506808491367715568749225945", "0.014589365814474071926061694463162680",
                 "0.0084049773734029677844341141057922179")),
    (model=:C3irr, kd="1.0000000000000000000000000000000000", epsilon="0.10000000000000000000000000000000000",
     speed="0.87706068810189848314445973240233588", crest="0.11369556525044180270624406998016982",
     drift="0.0061569685839430930573466863402307142", passage="0.044419806318900411779139902891461995",
     alpha="1.1330574211045209648532332488030452", beta="-0.50000000000000000000000000000000000",
     z="-0.47976028993386875259370510670989278", pressure="0.033891450843092137945934320884967974",
     velocity=("0.032803641395505618617923523602089580", "0.037692471210361515758951071707697263"),
     acceleration=("0.068438617021350510521705055519471251", "-0.0096842447780824643124663934961501126"),
     jacobian="1.0009398189985909910826063995544460", curl="0.000063856784110429965127936485453141230",
     delta="0",
     integrated=("-0.0000085878511837058734301697834148397980", "0.0024617033737950063804641619774822665",
                 "0.0024487160860694689212987306459662700", "0.0052578409267278829121591680850838378",
                 "0.0033393941784365334526351131301875748"),
     formal=("0", "0.0025000000000000000000000000000000000",
                 "0.0025000000000000000000000000000000000", "0.0052572056477178320775835148216302712",
                 "0.0033848319423779845841346807856407730")),
    (model=:C3rot, kd="0.78539816339744830961566084581987572", epsilon="0.15707963267948966192313216916397514",
     speed="0.83165156659308592630928949823709744", crest="0.21328774592482011860978577474881551",
     drift="0", passage="0",
     alpha="1.2169852982065971132870987529819237", beta="-0.39269908169872415480783042290993786",
     z="-0.37160384846019502075131310245714853", pressure="0.044335507936890543659795644296884517",
     velocity=("0.033391719315407607443940839836147972", "0.066359829152046561371017457980062998"),
     acceleration=("0.13647241504775712231107608481252603", "0.018205973842714046503472873997119032"),
     jacobian="1.0017121415937938873201027646537021", curl="0.024727428478666949779221879597261465",
     delta="0",
     integrated=("0.00000035354468297515131004222688699209416", "0.0056708553904699579627328166783334496",
                 "0.0054862933829283847113551774829140247", "0.014290690224763611839187785297718266",
                 "0.0076003221087620624197798416889495314"),
     formal=("0", "0.0061685027506808491367715568749225945",
                 "0.0061685027506808491367715568749225945", "0.014589365814474071926061694463162680",
                 "0.0084049773734029677844341141057922179")),
    (model=:C3rot, kd="1.0000000000000000000000000000000000", epsilon="0.10000000000000000000000000000000000",
     speed="0.87597578054746444332992329961556431", crest="0.11369556525044180270624406998016982",
     drift="0", passage="0",
     alpha="1.1332695912097043222479165786174790", beta="-0.50000000000000000000000000000000000",
     z="-0.47967821654621011789739312094991428", pressure="0.033824942065711782201205753348571239",
     velocity=("0.033650549261493607692673176030472774", "0.037782311621936487720575926423471814"),
     acceleration=("0.068298888040790206583981603763482709", "-0.0097027515205829532834729506312490527"),
     jacobian="1.0009783555500051588782725334685864", curl="0.0074463324991859755221561504978743738",
     delta="0",
     integrated=("0.000000058282837041532319929252112271015555", "0.0024591309603535514093702794525218410",
                 "0.0024494887780972079483585501530674683", "0.0052504148796032540946751099772556519",
                 "0.0033225100471248012030421023262753341"),
     formal=("0", "0.0025000000000000000000000000000000000",
                 "0.0025000000000000000000000000000000000", "0.0052572056477178320775835148216302712",
                 "0.0033848319423779845841346807856407730")),
)

function _lag_test_solver(model)
    model in (:G,:C3rot) && return GerstnerSolver()
    return LagrangianSolver(formulation = model === :B5 ? :buldakov : :clamond)
end

function _lag_test_wave(::Type{T}, model, h, e; current=zero(T), current_type=:stokes,
                        center=zero(T), samples=32) where {T}
    p = SteadyWaveProblem(T; steepness=e, depth=h, wavenumber=one(T),
                          gravity=one(T), density=one(T), samples, current, current_type, center)
    return solve(p,_lag_test_solver(model))
end

function _lag_test_integrals(a)
    return (a.impulse, a.kinetic_energy, a.potential_energy, a.radiation_stress, a.wave_power)
end

function _lag_test_reference(::Type{T}, ref) where {T}
    num(s) = parse(T,s)
    h = ref.kd == "inf" ? T(Inf) : num(ref.kd)
    e = num(ref.epsilon)
    w = _lag_test_wave(T,ref.model,h,e)
    tol = T === BigFloat ? num("1e-32") : num("2e-14")
    @test w.diagnostics.converged
    @test w.speed ≈ num(ref.speed) atol=tol rtol=0
    @test w.crest ≈ num(ref.crest) atol=tol rtol=0
    @test w.crest - w.trough ≈ 2*e atol=tol rtol=0
    @test w.diagnostics.integral_checks.min_jacobian > 0
    if ref.model === :B5
        @test coefficients(w).buldakov_ke ≈ num(ref.delta) atol=tol rtol=0
    end
    drift = stokes_drift(w)
    @test drift.lab_drift ≈ num(ref.drift) atol=tol rtol=0
    @test drift.displacement_per_passage ≈ num(ref.passage) atol=tol rtol=0
    @test drift.passage_period ≈ w.wavelength/(w.speed-drift.lab_drift) atol=tol rtol=0

    p = lagrangian_map(w,num(ref.alpha),num(ref.beta))
    @test p.x ≈ T(π)/3 atol=tol rtol=0
    @test p.z ≈ num(ref.z) atol=tol rtol=0
    @test p.pressure ≈ num(ref.pressure) atol=tol rtol=0
    @test p.gauge_pressure ≈ num(ref.pressure)-num(ref.z) atol=tol rtol=0
    @test p.jacobian ≈ num(ref.jacobian) atol=tol rtol=0
    @test p.vorticity ≈ num(ref.curl) atol=tol rtol=0
    @test p.theta == p.phase
    for j in 1:2
        @test p.velocity[j] ≈ num(ref.velocity[j]) atol=tol rtol=0
        @test p.acceleration[j] ≈ num(ref.acceleration[j]) atol=tol rtol=0
    end
    q = @inferred bulk_fields(w,p.x,p.z)
    @test q.gradient[2][1]-q.gradient[1][2] ≈ p.vorticity atol=tol rtol=0
    @test q.pressure ≈ p.pressure atol=tol rtol=0
    @test isnan(q.potential) == (ref.model in (:G,:C3rot))
    for (evaluation,entries) in ((:reported,ref.integrated),(:formal,ref.formal))
        values = _lag_test_integrals(invariants(w;evaluation))
        for (v,s) in zip(values,entries)
            @test v ≈ num(s) atol=tol rtol=0
        end
    end
    if T === Float64
        a, b = invariants(w), invariants(w;evaluation=:integrated)
        @test length(a) == 19
        @test keys(a) == keys(b) == keys(invariants(w;evaluation=:formal))
        for key in keys(a)
            if isnothing(a[key])
                @test isnothing(b[key])
            else
                @test a[key] ≈ b[key] atol=1e-11 rtol=0
            end
        end
        @test WaterWaveBase.potential_energy(w) ≈ a.potential_energy*w.wavelength
        if ref.model === :G
            @test iszero(a.impulse)
            @test a.kinetic_energy == a.potential_energy == a.radiation_stress
            @test a.wave_power == w.speed*a.kinetic_energy
        end
    end
end

@testset "Material-coordinate reference waves" begin
    for ref in _LAG_REFERENCE
        @testset "$(ref.model), ε = $(ref.epsilon)" begin
            _lag_test_reference(Float64,ref)
            setprecision(BigFloat,192) do
                _lag_test_reference(BigFloat,ref)
            end
        end
    end
end

# Pressure per density has derivative −gJ in the vertical material
# coordinate. Inverting independently gives P_x = −gq sinθ, P_z = −g(1−q cosθ).
function _lag_exact_euler(::Type{T}, atol) where {T}
    w = gerstner_wave(wavenumber=T(5)/4, steepness=T(3)/5, gravity=T(3)/2,
                      density=T(7)/4, center=T(1)/8, samples=32)
    α, β, t = T(7)/10, -T(2)/5, T(1)/5
    a = lagrangian_map(w,α,β;t)
    f = bulk_fields(w,a.x,a.z;t)
    q = coefficients(w).epsilon*exp(w.k*β)
    s,c = sincos(w.k*(α-w.speed*t))
    J = 1-q^2
    g = w.gravity
    px, pz = -g*q*s, -g*(1-q*c)
    u,v = f.velocity
    (ux,uz),(wx,wz) = f.gradient
    ax = f.local_acceleration[1] + u*ux + v*uz
    az = f.local_acceleration[2] + u*wx + v*wz
    @test abs(ax+px) < atol
    @test abs(az+pz+g) < atol
    @test abs(ax-a.acceleration[1]) < atol
    @test abs(az-a.acceleration[2]) < atol
    @test abs(ux+wz) < atol
    @test abs(wx-uz-2w.k*w.speed*q^2/J) < atol
    @test abs(a.vorticity-(wx-uz)) < atol
    @test abs(a.jacobian-J) < atol
    @test iszero(lagrangian_map(w,α,zero(T);t).gauge_pressure)
    @test abs(f.gauge_pressure/w.density + g*β - g*(q^2-coefficients(w).epsilon^2)/(2w.k)) < atol
    @test abs(f.streamfunction + w.speed*β - w.speed*(q^2-coefficients(w).epsilon^2)/(2w.k)) < atol
    @test abs(f.pressure - f.gauge_pressure - w.density*g*a.z) < atol
    @test abs(a.drift) == 0
    @test iszero(stokes_drift(w,w.k*β).stokes_drift)
    p = lagrangian_map(w,α,β)
    path = particle_trajectory(w,p.x,p.z,T[0,w.period/4,w.period,-w.period])
    @test path.x[3] == path.x[4] == p.x
    @test path.z[3] == path.z[4] == p.z
    @test path.passages == [0,0,1,-1]
    @test path.residual < atol
end

# A fourth-order symmetric difference probes pressure without using the
# implementation of the velocity gradient. The interior point stays wet.
function _lag_test_residual(model,h,e)
    w = _lag_test_wave(Float64,model,h,e)
    a = lagrangian_map(w,0.8,-0.31)
    f = bulk_fields(w,a.x,a.z)
    u,v = a.velocity
    (ux,uz),(wx,wz) = f.gradient
    d = 0.0002
    P(x,z) = bulk_fields(w,x,z).gauge_pressure
    derivative(fun) = (8*(fun(d)-fun(-d)) - (fun(2d)-fun(-2d)))/(12d)
    px = derivative(t -> P(a.x+t,a.z))
    pz = derivative(t -> P(a.x,a.z+t))
    rx = f.local_acceleration[1]+u*ux+v*uz+px
    rz = f.local_acceleration[2]+u*wx+v*wz+pz+1
    curl = model === :C3rot ? e^2*w.representation.c0*sinh(2*(h-0.31))/sinh(h)^2 : 0.0
    @test abs(wx-uz-a.vorticity) < 1e-14
    @test abs(a.acceleration[1]+px-rx) < 1e-13
    @test abs(a.acceleration[2]+pz+1-rz) < 1e-13
    if model === :C3rot
        # The denominator in the first term of (8.2c) must also be 1−S.
        r = w.representation
        J = 1+e^2*(r.T_param-r.S*cosh(2*(h-0.31)))/(1-r.S)
        @test abs(a.jacobian-J) < 6*e^4
    end
    return (momentum=hypot(rx,rz), mass=abs(ux+wz), rotation=abs(wx-uz-curl),
            surface=w.diagnostics.bernoulli_residual)
end

@testset "Euler equations, circulation and free surface" begin
    _lag_exact_euler(Float64,1e-14)
    _lag_exact_euler(Double64,parse(Double64,"1e-30"))
    for (model,h,n) in ((:C7,Inf,7),(:B5,Inf,5),(:C3irr,1.0,3),(:C3rot,1.0,3))
        a = _lag_test_residual(model,h,0.1)
        b = _lag_test_residual(model,h,0.05)
        for key in keys(a)
            if model === :B5 && key === :mass
                @test max(a.mass,b.mass) < 1e-14
            else
                @test 2.0^(n+0.5) < a[key]/b[key] < 2.0^(n+1.5)
            end
        end
    end
end

function _lag_discrepancies(h,e)
    data = (; wavenumber=1.0, gravity=1.0, density=1.0, depth=h, steepness=e, samples=32)
    w = lagrangian_wave(;data...)
    exact = ssgw(h,e;nodes=64)
    st = stokes_series(;data...)
    return (abs(w.speed-exact.speed),abs(w.crest-exact.crest),
            abs(w.speed-st.speed),abs(w.crest-st.crest))
end

function _lag_midpoint_difference(e)
    data = (; order=5, wavenumber=1.0, steepness=e, gravity=1.0, density=1.0, samples=32)
    a = lagrangian_wave(;data...)
    b = lagrangian_wave(;data...,formulation=:buldakov)
    δ = coefficients(b).buldakov_ke
    @test abs(e-δ-δ^3-25δ^5/6) < 40δ^7
    @test b.crest-b.trough ≈ 2*e atol=3e-15
    # Compare at equal Eulerian coordinates, since the vertical labels differ.
    p, q = bulk_fields(a,0.7,-0.4), bulk_fields(b,0.7,-0.4)
    return (abs(a.crest-b.crest), abs(a.speed-b.speed), abs(p.pressure-q.pressure),
            hypot((p.velocity .- q.velocity)...))
end

@testset "Independent conformal and Stokes waves and the fifth-order midpoint" begin
    for h in (1.0, Inf)
        a = _lag_discrepancies(h,0.08)
        b = _lag_discrepancies(h,0.04)
        for i in 1:4
            order = isinf(h) ? (i <= 2 ? 8 : 6) : 4
            @test 2.0^(order-0.5) < a[i]/b[i] < 2.0^(order+0.5)
        end
    end
    a, b = _lag_midpoint_difference(0.08), _lag_midpoint_difference(0.04)
    for i in eachindex(a)
        @test 2.0^5.5 < a[i]/b[i] < 2.0^6.5
    end
    w = lagrangian_wave(wavenumber=1.0, depth=π/4, steepness=π/20,
                        current_type=:stokes, gravity=1.0, density=1.0)
    @test (w.crest-w.trough)/w.depth ≈ 0.4 atol=2e-15 rtol=0
    @test w.stokes_current == 0
    @test w.eulerian_current < 0
    @test w.speed == w.stokes_speed
    @test w.mean_fluid_speed ≈ w.speed+w.wave_volume_flux/w.depth
    @test stokes_drift(w,-1).lab_drift < 0 < stokes_drift(w).lab_drift
end

function _lag_roundtrip(w)
    r = w.representation
    for l in (0.0,-0.4,-1.0)
        β = r.deep ? l/w.k : l*w.depth
        t = 0.43
        points = lagrangian_map(w,[0.0,0.6,-4.7,8.2],fill(β,4);t)
        for a in points
            @test a.X ≈ a.x-w.center-w.speed*t atol=1e-14 rtol=0
            @test a.phase_speed+a.drift ≈ w.speed atol=1e-14 rtol=0
            @test a.jacobian > 0
            q = bulk_fields(w,a.x,a.z;t)
            for i in 1:2
                @test q.velocity[i] ≈ a.velocity[i] atol=1e-13 rtol=0
                @test q.acceleration[i] ≈ a.acceleration[i] atol=1e-13 rtol=0
            end
            @test q.pressure ≈ a.pressure atol=1e-13 rtol=0
            @test q.gauge_pressure ≈ a.gauge_pressure atol=1e-13 rtol=0
            @test q.gradient[2][1]-q.gradient[1][2] ≈ a.vorticity atol=1e-13 rtol=0
        end
        line = streamline(w,l;angles=[-1.3,0.2,0.0,2.4],t)
        @test line.level == l
        @test line.angles ≈ w.k .* (line.x .- w.center .- w.speed*t)
        ψ = [bulk_fields(w,x,z;t).streamfunction for (x,z) in zip(line.x,line.z)]
        @test maximum(ψ)-minimum(ψ) < 1e-13
        if l == 0
            sf = sample_uniform(w,line.x;t)
            @test sf.eta ≈ line.z atol=1e-13 rtol=0
            @test maximum(abs,ψ) < 1e-13
            if w.method === :lagrangian
                for i in eachindex(line.x)
                    @test sf.psi[i] ≈ bulk_fields(w,line.x[i],line.z[i];t).potential atol=1e-13
                end
            end
        elseif !r.deep && l == -1
            @test all(==(-w.depth),line.z)
            @test first(ψ) ≈ w.volume_flux atol=1e-13
        end

        drift = stokes_drift(w,l)
        p = lagrangian_map(w,7.2,β)
        @test drift.passage_period ≈ w.wavelength/p.phase_speed
        @test drift.lab_drift ≈ p.drift atol=1e-14
        @test drift.lab_drift ≈ w.eulerian_current+drift.stokes_drift atol=1e-14
        times = [0.0, -1.0, 0.37, 3.0, 0.37] .* drift.passage_period
        a = particle_trajectory(w,p.x,p.z,times)
        @test a.beta ≈ l atol=1e-13 rtol=0
        @test a.passages == [0,-1,0,3,0]
        @test a.residual < 1e-13
        @test a.x[4] ≈ p.x+3drift.displacement_per_passage atol=1e-13 rtol=0
        @test a.z[4] ≈ p.z atol=1e-13 rtol=0
        for i in eachindex(times)
            exact = lagrangian_map(w,7.2,β;t=times[i])
            @test a.x[i] ≈ exact.x atol=1e-13 rtol=0
            @test a.z[i] ≈ exact.z atol=1e-13 rtol=0
        end
    end
end

const _LAG_MODELS = ((:G,Inf), (:C7,Inf), (:B5,Inf), (:C3rot,1.0), (:C3irr,1.0))

@testset "Laboratory coordinates, exact particle paths and currents" begin
    for (m,h) in _LAG_MODELS, kind in (:eulerian,:stokes)
        p = SteadyWaveProblem(wavenumber=1.4,depth=h,steepness=0.12,current=0.14,
                              current_type=kind,center=1.25,gravity=1.3,density=1.7,samples=32)
        w = solve(p,_lag_test_solver(m))
        _lag_roundtrip(w)
        @test (kind === :eulerian ? w.eulerian_current : w.stokes_current) == p.current
        if m === :G
            @test stokes_drift(w).stokes_drift == 0
            @test stokes_drift(w).lab_drift == p.current
            a = invariants(w;frame=:excess)
            @test a.wave_power ≈ (w.mean_fluid_speed+3p.current)*a.kinetic_energy
        end
        if isinf(h)
            @test invariants(w).impulse === nothing
            @test isfinite(invariants(w;frame=:excess).wave_power)
        else
            @test w.speed ≈ w.stokes_speed+w.stokes_current
            @test w.speed ≈ w.mean_fluid_speed+w.eulerian_current
            @test w.stokes_current-w.eulerian_current ≈ w.wave_volume_flux/h atol=1e-15
        end
        reported = invariants(w;frame=:excess)
        integrated = invariants(w;frame=:excess,evaluation=:integrated)
        for key in keys(reported)
            isnothing(reported[key]) && continue
            @test reported[key] ≈ integrated[key] atol=1e-11 rtol=0
        end
        p2 = SteadyWaveProblem(period=w.period,depth=h,height=p.height,current=p.current,
            current_type=kind,gravity=p.gravity,density=p.density,samples=32,bracket=(1.3,1.5))
        q = solve(p2,_lag_test_solver(m))
        @test q.k ≈ w.k atol=1e-13 rtol=0
        @test problem(q).specification === :period
        @test q.diagnostics.root_bracket !== nothing
        @test q.speed ≈ w.speed atol=1e-13 rtol=0
    end
end

function _lag_precision(::Type{T}, model, depth) where {T}
    h = T(depth)
    e = one(T)/10
    w = _lag_test_wave(T,model,h,e;samples=16)
    @test eltype(w) == T
    @test w.speed isa T
    @test coefficients(w).epsilon isa T
    @test w.diagnostics.precision_bits == precision(T)
    @test invariants(w).kinetic_energy isa T
    @test invariants(w;evaluation=:formal).wave_power isa T
    a = lagrangian_map(w,T(4)/5,-one(T)/3;t=T(3)/10)
    f = bulk_fields(w,a.x,a.z;t=T(3)/10)
    @test all(x -> x isa T, (a.x,a.z,a.phase,a.velocity...,a.acceleration...,a.jacobian,
                             a.vorticity,f.potential,f.streamfunction,f.gradient[2]...))
    @test abs(a.velocity[1]-f.velocity[1]) <= 64eps(T)
    @test abs(a.pressure-f.pressure) <= 64eps(T)
    @test abs(w.crest-w.trough-2*e) <= 64eps(T)
    p = SteadyWaveProblem(T; height=w.height, period=w.period, depth=h,
                          gravity=1,density=1,current_type=:stokes,samples=16)
    q = solve(p,w.solver)
    @test abs(q.k-one(T)) <= 64eps(T)
    @test abs(q.period-w.period) <= 64eps(T)*w.period
    if T === Float64
        _, promoted = WaterWaveBase.escalate_precision(w.problem,w,Double64)
        @test eltype(promoted) === Double64
        @test coefficients(promoted).epsilon == Double64(coefficients(w).epsilon)
        @test invariants(promoted).kinetic_energy isa Double64
        @test refine_precision(w,Double64).speed isa Double64
    end
end

@testset "Native precision and period recovery" begin
    for T in (Float32,Float64,Double64,BigFloat), (model,h) in _LAG_MODELS
        _lag_precision(T,model,h)
    end
end

@testset "Orders, limiting cases and invalid requests" begin
    params = (; gravity=1.0, density=1.0, wavenumber=1.0, samples=16)
    inputs = (; params..., steepness=0.1)
    for (model,h) in _LAG_MODELS
        maxorder = model === :C7 ? 7 : (model === :B5 ? 5 : 3)
        for order in 1:maxorder
            w = if model in (:G,:C3rot)
                gerstner_wave(; inputs..., depth=h, order)
            else
                lagrangian_wave(; inputs..., depth=h, order,
                                formulation=model === :B5 ? :buldakov : :clamond)
            end
            @test w.diagnostics.order == coefficients(w).order == order
            @test w.crest-w.trough ≈ w.height atol=3e-15 rtol=0
            @test all(isfinite,w.eta_sample)
            @test w.diagnostics.kinematic_residual < 1e-14
        end
        flat = _lag_test_wave(Float64,model,h,0.0)
        @test flat.crest == flat.trough == 0
        @test all(iszero,flat.eta_sample)
        @test iszero(stokes_drift(flat).lab_drift)
        @test iszero(invariants(flat).potential_energy)
        @test_throws DomainError lagrangian_map(flat,0,0.01)
        @test_throws DomainError streamline(flat,0.01)
        @test_throws DomainError bulk_fields(flat,0,0.01)
        @test_throws ArgumentError invariants(flat;frame=:bad)
        @test_throws ArgumentError invariants(flat;evaluation=:bad)
        if isfinite(h)
            @test_throws DomainError lagrangian_map(flat,0,-h-0.01)
            @test_throws DomainError bulk_fields(flat,0,-h-0.01)
            @test_throws DomainError stokes_drift(flat,-1.01)
        end
    end
    for wave in (lagrangian_wave,gerstner_wave)
        @test_throws ArgumentError wave(;inputs...,surface_tension=0.01)
        @test_throws ArgumentError wave(;inputs...,vorticity=-0.5)
    end
    @test_throws DomainError gerstner_wave(;params...,steepness=1.0)
    @test_throws DomainError gerstner_wave(;params...,steepness=1.01)
    @test_throws DomainError gerstner_wave(;params...,depth=1.0,steepness=1.5)
    @test_throws ArgumentError gerstner_wave(;inputs...,order=4)
    @test_throws ArgumentError lagrangian_wave(;inputs...,order=8)
    @test_throws ArgumentError lagrangian_wave(;inputs...,depth=1.0,order=4)
    @test_throws ArgumentError lagrangian_wave(;inputs...,formulation=:buldakov,depth=1.0)
    @test_throws ArgumentError lagrangian_wave(;inputs...,formulation=:buldakov,order=6)
    @test_throws ArgumentError lagrangian_map(stokes_series(;inputs...),0,0)
    @test_throws DimensionMismatch lagrangian_map(gerstner_wave(;inputs...),[0.0],[0.0,0.0])
    @test_throws DispersionRootError gerstner_wave(period=2π,height=0.1,gravity=1.0,
        current=-0.1,current_type=:eulerian)
    # Large finite kd exercises the scaled images without cosh overflow.
    for wave in (lagrangian_wave,gerstner_wave)
        w = wave(;inputs...,depth=1000.0)
        @test all(isfinite,w.eta_sample)
        @test lagrangian_map(w,0,-1000).z == -1000
        @test isfinite(bulk_fields(w,0,-1).pressure)
    end
end

@testset "Resolved labels close to a cycloid" begin
    for e in (0.99,0.999)
        w = gerstner_wave(steepness=e, wavenumber=1.0, gravity=1.0, density=1.0, samples=32)
        @test w.diagnostics.integral_checks.formal_min_jacobian ≈ (1-e)*(1+e)
        for α in (0.001,0.75,1.4,π), β in (0.0,-1e-5)
            a = lagrangian_map(w,α,β)
            f = @inferred bulk_fields(w,a.x,a.z)
            # Conditioning of the inverse grows like 1/J near the surface.
            @test maximum(abs.(a.velocity .- f.velocity)) < 4eps(Float64)/a.jacobian
        end
    end
end

@testset "Interior extrema of a shallow material wave" begin
    w = lagrangian_wave(wavenumber=1.0,gravity=1.0,density=1.0,depth=0.25,
                        steepness=1/128,order=2,samples=32)
    # At order two the elevation is quadratic in cos(θ). Recover the
    # vertex independently from three material samples, between grid nodes.
    z0, zm, zπ = (lagrangian_map(w,α,0).z for α in (0.0,π/2,π))
    a, b = (z0+zπ)/2-zm, (z0-zπ)/2
    @test -1 < -b/(2a) < 1
    @test w.crest == z0
    @test w.trough ≈ zm-b^2/(4a) atol=1e-16 rtol=0
    @test w.trough < minimum(w.eta_sample) < zπ
    @test w.diagnostics.height_residual ≈ z0-w.trough-w.height atol=1e-16 rtol=0
    @test w.diagnostics.height_residual > 0.04w.height
    @test w.diagnostics.min_depth == w.depth+w.trough
    io = IOBuffer()
    write_fenton_solution(io,w)
    solution = read_fenton_solution(seekstart(io))
    @test !isempty(solution.B) && all(isfinite,solution.B)
end

@testset "Moving flux and actual bed variance under a uniform current" begin
    for model in (:C3rot,:C3irr)
        base = _lag_test_wave(Float64,model,1.0,0.15;current_type=:eulerian)
        S = invariants(base).momentum_flux
        variance = conformal_diagnostics(base).bed_variance
        @test variance > 0
        for current in (-0.75,0.0,0.5)
            w = _lag_test_wave(Float64,model,1.0,0.15;current,current_type=:eulerian)
            @test invariants(w).momentum_flux == S
            @test invariants(w;frame=:excess).momentum_flux == S
            @test conformal_diagnostics(w).bed_variance == variance
            @test invariants(w;evaluation=:integrated).momentum_flux ≈ S atol=1e-12 rtol=0
            # Uniform physical samples weight the material velocity by dx.
            ub = [bulk_fields(w,w.wavelength*j/200,-w.depth).velocity[1] for j in 0:199]
            mean = sum(ub)/length(ub)
            @test sum(abs2,ub)/length(ub) ≈ invariants(w).bed_velocity_mean_square atol=1e-14 rtol=0
            @test sum(abs2,ub .- mean)/length(ub) ≈ variance atol=1e-14 rtol=0
        end
    end
end

@testset "Shallow depth and a nearly cycloidal crest" begin
    p = SteadyWaveProblem(Float32;wavenumber=1,gravity=1,density=1,depth=1e-4,
                          steepness=1e-14,samples=32)
    bound = coefficients(solve(p,GerstnerSolver())).max_steepness
    @test bound isa Float32
    @test isfinite(bound)
    @test bound ≈ sqrt(1.5f0) rtol=2eps(Float32)

    w = _lag_test_wave(Float64,:G,Inf,prevfloat(1.0))
    setprecision(BigFloat,192) do
        ref = refine_precision(w,BigFloat)
        for x in (1e-30,1e-23,-1e-23,1e-15)
            velocity = only(sample_uniform(w,[x]).w)
            reference = only(sample_uniform(ref,[BigFloat(x)]).w)
            @test velocity ≈ reference rtol=1e-12 atol=0
            # The velocity determines the material angle on the crest side.
            θ = asin(velocity/coefficients(w).epsilon)
            @test lagrangian_map(w,θ,0).x ≈ x rtol=1e-12 atol=0
        end
    end
    for (e,center) in ((0.99,0.0),(0.999,0.0),(0.9999,10.0))
        steep = _lag_test_wave(Float64,:G,Inf,e;center)
        check = invariants(steep;evaluation=:integrated)
        @test abs(check.impulse) < 1e-11
        for (q,exact) in zip(_lag_test_integrals(check),_lag_test_integrals(invariants(steep)))
            @test q ≈ exact atol=1e-11 rtol=0
        end
    end
end

@testset "Translations differentiate the represented surface potential" begin
    W = WaterWaveBase
    for (model,depth) in _LAG_MODELS
        w = _lag_test_wave(Float64,model,depth,0.15;center=0.23,current=0.28,current_type=:eulerian)
        p = w.problem
        sym = only(W.symmetries(p))
        derivative = [SteadyWaterWaves._lag_surface_phi_derivative(w,x,0.0) for x in w.x_sample]
        generator = W.symmetry_generator(p,sym,w)
        if model in (:G,:C3rot)
            @test all(isnan,derivative)
            @test all(isnan,generator.psi)
            @test all(isnan,generator.psi_periodic)
            continue
        end
        # A positive translation differentiates with respect to the centre,
        # introducing the opposite sign to the spatial derivative.
        h = 1e-4
        shifted = [W.apply_symmetry(p,sym,w,s) for s in (-2h,-h,h,2h)]
        @test generator.psi_periodic == -derivative
        for (key,values) in ((:psi_sample,generator.psi),(:psi_periodic_sample,generator.psi_periodic))
            a, b, c, d = (getproperty(q,key) for q in shifted)
            fd = (8*(c-b) - (d-a))/(12h)
            @test maximum(abs,values-fd) < 1e-10
        end
    end
end
