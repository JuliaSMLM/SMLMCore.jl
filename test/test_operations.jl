using SMLMCore, Test

# A camera that wraps another camera and adds a fixed background pattern
struct WrappedTestCamera{C<:SMLMCore.AbstractCamera} <: SMLMCore.AbstractCamera
    base::C
    background::Matrix{Float64}
end
# A camera that keeps its calibration in a struct, and one that holds a tuple of cameras
struct TestCalibration
    gain::Matrix{Float64}
end
struct CalibratedTestCamera <: SMLMCore.AbstractCamera
    pixel_edges_x::Vector{Float64}
    pixel_edges_y::Vector{Float64}
    calibration::TestCalibration
end
struct PairTestCamera <: SMLMCore.AbstractCamera
    cameras::Tuple{IdealCamera{Float64},IdealCamera{Float64}}
end
# An immutable emitter type, and one whose frame and dataset are properties, not fields
struct ImmutableTestEmitter <: SMLMCore.AbstractEmitter
    x::Float64
    y::Float64
    frame::Int32
    dataset::Int32
end
mutable struct PropertyTestEmitter <: SMLMCore.AbstractEmitter
    x::Float64
    y::Float64
    fr::Int
    ds::Int
end
const _PROPMAP = (frame = :fr, dataset = :ds)
Base.getproperty(e::PropertyTestEmitter, s::Symbol) = getfield(e, get(_PROPMAP, s, s))
Base.setproperty!(e::PropertyTestEmitter, s::Symbol, v) = setfield!(e, get(_PROPMAP, s, s), v)
# Emitter types with a frame field and no dataset field, one mutable and one immutable
mutable struct FrameOnlyMutable <: SMLMCore.AbstractEmitter
    x::Float64
    frame::Int
end
struct FrameOnlyImmutable <: SMLMCore.AbstractEmitter
    x::Float64
    frame::Int
end
# A dataset that may be nothing; a setter that keeps a derived field in step; a field that may
# be left undefined
mutable struct MaybeDatasetEmitter <: SMLMCore.AbstractEmitter
    frame::Int
    dataset::Union{Nothing,Int}
end
mutable struct TimedTestEmitter <: SMLMCore.AbstractEmitter
    frame::Int
    dataset::Int
    t::Float64                      # frame * 0.01 s, kept in step by setproperty!
end
function Base.setproperty!(e::TimedTestEmitter, s::Symbol, v)
    setfield!(e, s, convert(fieldtype(TimedTestEmitter, s), v))
    s === :frame && setfield!(e, :t, 0.01 * v)
    return v
end
mutable struct ExtraTestEmitter <: SMLMCore.AbstractEmitter
    frame::Int
    dataset::Int
    extra::Vector{Float64}
    ExtraTestEmitter(f, d) = new(f, d)
    ExtraTestEmitter(f, d, v) = new(f, d, v)
end
struct ImmutableMaybeDataset <: SMLMCore.AbstractEmitter
    frame::Int
    dataset::Union{Nothing,Int}
end
# Immutable emitters whose constructors can leave trailing fields unset
struct ImmutableExtraEmitter <: SMLMCore.AbstractEmitter
    frame::Int
    dataset::Int
    extra::Vector{Float64}
    ImmutableExtraEmitter(f, d) = new(f, d)
    ImmutableExtraEmitter(f, d, v) = new(f, d, v)
end
struct LateNumbersEmitter <: SMLMCore.AbstractEmitter
    extra::Vector{Float64}
    frame::Int
    dataset::Int
    LateNumbersEmitter() = new()
    LateNumbersEmitter(v, f, d) = new(v, f, d)
end
# An SMLD type that stores its counts as another integer type
struct CountTestSMLD{E<:SMLMCore.AbstractEmitter,C<:Integer} <: SMLMCore.AbstractSMLD
    emitters::Vector{E}
    camera::SMLMCore.AbstractCamera
    n_frames::C
    n_datasets::C
    metadata::Dict{String,Any}
end
# A camera with a dictionary of settings, and one with a vector of vectors
struct Setting
    value::Vector{Float64}
end
struct DictTestCamera <: SMLMCore.AbstractCamera
    settings::AbstractDict
end
struct NestedTestCamera <: SMLMCore.AbstractCamera
    maps::Vector{Vector{Float64}}
end
# A camera with a cache field that may be left undefined
struct CachedTestCamera <: SMLMCore.AbstractCamera
    pixel_edges_x::Vector{Float64}
    pixel_edges_y::Vector{Float64}
    cache::Vector{Float64}
    CachedTestCamera(x, y) = new(x, y)
    CachedTestCamera(x, y, c) = new(x, y, c)
end
# A camera that lists cameras, itself included (a cycle)
struct ListingTestCamera <: SMLMCore.AbstractCamera
    pixel_edges_x::Vector{Float64}
    pixel_edges_y::Vector{Float64}
    cameras::Vector{Any}
end
function self_listing_camera()
    cam = ListingTestCamera([0.0, 0.1], [0.0, 0.1], Any[])
    push!(cam.cameras, cam)
    return cam
end
# A mutable camera type whose field refers back to the camera
mutable struct SelfTestCamera <: SMLMCore.AbstractCamera
    pixel_edges_x::Vector{Float64}
    me::Any
    function SelfTestCamera(x)
        c = new(x)
        c.me = c
        return c
    end
end
# A camera holding a mutable instrument object that has no == method
mutable struct TestInstrument
    name::String
end
struct InstrumentTestCamera <: SMLMCore.AbstractCamera
    pixel_edges_x::Vector{Float64}
    pixel_edges_y::Vector{Float64}
    inst::TestInstrument
end
# Cameras with abstractly typed fields, which may hold arrays or tuples of different types
struct AbstractMapsTestCamera <: SMLMCore.AbstractCamera
    maps::AbstractArray
end
struct TupleTestCamera <: SMLMCore.AbstractCamera
    t::Tuple
end
struct AbstractBaseTestCamera <: SMLMCore.AbstractCamera
    base::SMLMCore.AbstractCamera
end
# A camera holding a setting whose == returns missing
struct MissingEqSetting
    value::Vector{Float64}
end
Base.:(==)(::MissingEqSetting, ::MissingEqSetting) = missing
struct MissingEqTestCamera <: SMLMCore.AbstractCamera
    setting::MissingEqSetting
end

@testset "SMLD Operations" begin
    # Setup helper function to create test data
    function create_test_smld(frame_range, dataset_num=1)
        cam = IdealCamera(1:512, 1:512, 0.1)
        emitters = [
            Emitter2DFit{Float64}(1.0, 2.0, 1000.0, 10.0, 0.01, 0.01, 50.0, 2.0,
                                frame=f, dataset=dataset_num, track_id=1, id=i)
            for (i, f) in enumerate(frame_range)
        ]
        return BasicSMLD(emitters, cam, maximum(frame_range), dataset_num, 
                        Dict{String,Any}("original_frames" => frame_range))
    end

    @testset "cat_smld" begin
        @testset "Basic Concatenation" begin
            smld1 = create_test_smld(1:2)
            smld2 = create_test_smld(3:4)
            
            # Test varargs version
            result = cat_smld(smld1, smld2)
            @test length(result.emitters) == 4
            @test result.n_frames == 4
            @test result.n_datasets == 1
            
            # Test vector version
            result_vec = cat_smld([smld1, smld2])
            @test length(result_vec.emitters) == 4
            @test result_vec.n_frames == 4
        end

        @testset "Camera Compatibility" begin
            smld1 = create_test_smld(1:2)
            # Create SMLD with different camera
            cam2 = IdealCamera(1:256, 1:256, 0.1)
            emitters2 = [
                Emitter2DFit{Float64}(1.0, 2.0, 1000.0, 10.0, 0.01, 0.01, 50.0, 2.0)
            ]
            smld2 = BasicSMLD(emitters2, cam2, 1, 1, Dict{String,Any}())
            
            # Should error on different cameras
            @test_throws ErrorException cat_smld(smld1, smld2)
        end

        @testset "Camera Calibration" begin
            # Same pixels, different calibration: not the same camera
            em = [Emitter2DFit{Float64}(1.0, 2.0, 1000.0, 10.0, 0.01, 0.01, 50.0, 2.0)]
            rn = fill(1.5, 16, 16); rn[3, 4] = 2.0
            s_map = BasicSMLD(em, SCMOSCamera(16, 16, 0.1, rn), 1, 1, Dict{String,Any}())
            s_scalar = BasicSMLD(em, SCMOSCamera(16, 16, 0.1, 1.5), 1, 1, Dict{String,Any}())
            s_gain = BasicSMLD(em, SCMOSCamera(16, 16, 0.1, rn; gain = 0.5), 1, 1, Dict{String,Any}())
            @test_throws ErrorException cat_smld(s_map, s_scalar)
            @test_throws ErrorException merge_smld(s_map, s_scalar)
            @test_throws ErrorException cat_smld(s_map, s_gain)
            @test_throws ErrorException merge_smld(s_map, s_gain)

            # Equal cameras built separately are the same camera
            s_map2 = BasicSMLD(em, SCMOSCamera(16, 16, 0.1, copy(rn)), 1, 1, Dict{String,Any}())
            @test length(cat_smld(s_map, s_map2).emitters) == 2
            @test length(merge_smld(s_map, s_map2).emitters) == 2

            # A scalar calibration and a uniform map of the same value are different cameras
            s_uniform = BasicSMLD(em, SCMOSCamera(16, 16, 0.1, fill(1.5, 16, 16)), 1, 1, Dict{String,Any}())
            @test_throws ErrorException merge_smld(s_scalar, s_uniform)

            # The error names the input and the fields that differ, or the two camera types
            errmsg(f) = try
                f(); ""
            catch e
                e isa ErrorException ? e.msg : string(typeof(e))
            end
            s_gq = BasicSMLD(em, SCMOSCamera(16, 16, 0.1, rn; gain = 0.5, qe = 0.9), 1, 1, Dict{String,Any}())
            @test errmsg(() -> merge_smld(s_map, s_map2, s_gain)) ==
                "Cannot merge SMLDs with different cameras: input 3's camera differs from input 1's in field gain"
            @test errmsg(() -> cat_smld(s_map, s_gq)) ==
                "Cannot concatenate SMLDs with different cameras: input 2's camera differs from input 1's in fields gain, qe"
            @test occursin("in field readnoise", errmsg(() -> cat_smld(s_map, s_scalar)))
            s_ideal = BasicSMLD(em, IdealCamera(1:16, 1:16, 0.1), 1, 1, Dict{String,Any}())
            # (a type prints with or without its module, depending on where the test runs)
            msg = errmsg(() -> merge_smld(s_map, s_ideal))
            @test occursin("input 2's camera differs from input 1's in type (", msg)
            @test occursin(r"\(\S*IdealCamera\{Float64\}, not \S*SCMOSCamera\{Float64\}\)$", msg)

            # Calibration held in a struct, and a tuple of cameras, compare by value
            cc(g) = CalibratedTestCamera([0.0, 0.1], [0.0, 0.1], TestCalibration(fill(g, 1, 1)))
            @test SMLMCore.is_same_camera(cc(2.0), cc(2.0))
            @test !SMLMCore.is_same_camera(cc(2.0), cc(3.0))
            pc(p) = PairTestCamera((IdealCamera(1:4, 1:4, 0.1), IdealCamera(1:4, 1:4, p)))
            @test SMLMCore.is_same_camera(pc(0.1), pc(0.1))
            @test !SMLMCore.is_same_camera(pc(0.1), pc(0.2))

            # A camera that wraps another is compared field by field, the wrapped camera included
            base = IdealCamera(1:16, 1:16, 0.1)
            bg = fill(2.0, 16, 16)
            @test SMLMCore.is_same_camera(WrappedTestCamera(base, bg), WrappedTestCamera(IdealCamera(1:16, 1:16, 0.1), copy(bg)))
            @test !SMLMCore.is_same_camera(WrappedTestCamera(base, bg), WrappedTestCamera(base, bg .+ 1))
            @test !SMLMCore.is_same_camera(WrappedTestCamera(base, bg), WrappedTestCamera(IdealCamera(1:16, 1:16, 0.2), bg))

            # Edges compare with == as before (-0.0 == 0.0); NaN matches NaN, in a map or in edges
            @test SMLMCore.is_same_camera(IdealCamera([-0.0, 0.1], [0.0, 0.1]), IdealCamera([0.0, 0.1], [0.0, 0.1]))
            rn_nan = copy(rn); rn_nan[1, 1] = NaN
            @test SMLMCore.is_same_camera(SCMOSCamera(16, 16, 0.1, rn_nan), SCMOSCamera(16, 16, 0.1, copy(rn_nan)))
            @test SMLMCore.is_same_camera(IdealCamera([NaN, 0.1], [0.0, 0.1]), IdealCamera([NaN, 0.1], [0.0, 0.1]))
            rn_negnan = copy(rn); rn_negnan[1, 1] = -NaN    # another NaN bit pattern: == fails, isequal matches
            @test SMLMCore.is_same_camera(SCMOSCamera(16, 16, 0.1, rn_nan), SCMOSCamera(16, 16, 0.1, rn_negnan))
            # NaN and a -0.0 in the same map or edges: neither == nor isequal alone matches them
            rn_nz = copy(rn_nan); rn_nz[2, 1] = -0.0
            rn_pz = copy(rn_nan); rn_pz[2, 1] = 0.0
            @test SMLMCore.is_same_camera(SCMOSCamera(16, 16, 0.1, rn_nz), SCMOSCamera(16, 16, 0.1, rn_pz))
            @test SMLMCore.is_same_camera(IdealCamera([NaN, -0.0, 0.1], [0.0, 0.1]), IdealCamera([NaN, 0.0, 0.1], [0.0, 0.1]))
            @test !SMLMCore.is_same_camera(IdealCamera([NaN, -0.0, 0.1], [0.0, 0.1]), IdealCamera([NaN, 0.05, 0.1], [0.0, 0.1]))

            # A field left undefined matches only one left undefined
            e2 = [0.0, 0.1]
            @test SMLMCore.is_same_camera(CachedTestCamera(e2, e2), CachedTestCamera(copy(e2), copy(e2)))
            @test !SMLMCore.is_same_camera(CachedTestCamera(e2, e2), CachedTestCamera(e2, e2, [1.0]))
            @test SMLMCore.is_same_camera(CachedTestCamera(e2, e2, [1.0]), CachedTestCamera(e2, e2, [1.0]))

            # Dictionaries compare entry by entry, never by their internal storage
            dc(s, v) = DictTestCamera(Dict{String,Any}("serial" => s, "gain" => Setting([v])))
            @test SMLMCore.is_same_camera(dc("A1", 2.0), dc("A1", 2.0))
            @test !SMLMCore.is_same_camera(dc("A1", 2.0), dc("B2", 2.0))
            @test !SMLMCore.is_same_camera(dc("A1", 2.0), dc("A1", 3.0))
            dn(g) = DictTestCamera(Dict{String,Float64}("gain" => g, "offset" => 100.0))
            @test all(SMLMCore.is_same_camera(dn(NaN), dn(NaN)) for _ in 1:20)
            @test !SMLMCore.is_same_camera(dn(NaN), dn(1.0))
            @test SMLMCore.is_same_camera(dn(1.0), DictTestCamera(Dict{String,Any}("offset" => 100, "gain" => 1.0)))
            # A dictionary with an extra key, or other keys, is a different camera, in either order
            dbig = DictTestCamera(Dict{String,Float64}("gain" => 1.0, "offset" => 100.0, "qe" => 0.7))
            @test !SMLMCore.is_same_camera(dn(1.0), dbig)
            @test !SMLMCore.is_same_camera(dbig, dn(1.0))
            @test !SMLMCore.is_same_camera(dn(1.0), DictTestCamera(Dict{String,Float64}("gain" => 1.0, "qe" => 0.7)))
            # missing matches missing (a map with missing entries)
            @test SMLMCore.is_same_camera(AbstractMapsTestCamera(Union{Missing,Float64}[missing, NaN, -0.0]), AbstractMapsTestCamera(Union{Missing,Float64}[missing, NaN, 0.0]))
            @test !SMLMCore.is_same_camera(AbstractMapsTestCamera(Union{Missing,Float64}[missing, 1.0]), AbstractMapsTestCamera(Union{Missing,Float64}[1.0, 1.0]))
            # An abstractly typed camera field holding cameras of two types is different, not an error
            @test !SMLMCore.is_same_camera(AbstractBaseTestCamera(IdealCamera(1:4, 1:4, 0.1)), AbstractBaseTestCamera(SCMOSCamera(4, 4, 0.1, 1.5)))
            @test SMLMCore.is_same_camera(AbstractBaseTestCamera(IdealCamera(1:4, 1:4, 0.1)), AbstractBaseTestCamera(IdealCamera(1:4, 1:4, 0.1)))

            # Arrays with empty slots compare without throwing, also when their types differ
            nv() = (v = Vector{Vector{Float64}}(undef, 2); v[1] = [1.0]; v)
            @test SMLMCore.is_same_camera(NestedTestCamera(nv()), NestedTestCamera(nv()))
            w = nv(); w[2] = [2.0]
            @test !SMLMCore.is_same_camera(NestedTestCamera(nv()), NestedTestCamera(w))
            na() = (v = Vector{Any}(undef, 2); v[1] = [1.0]; v)
            @test SMLMCore.is_same_camera(AbstractMapsTestCamera(nv()), AbstractMapsTestCamera(na()))
            wa = na(); wa[2] = [1.0]
            @test !SMLMCore.is_same_camera(AbstractMapsTestCamera(nv()), AbstractMapsTestCamera(wa))
            nb = Vector{Any}(undef, 2); nb[1] = 1.0
            @test !SMLMCore.is_same_camera(AbstractMapsTestCamera([1.0, 2.0]), AbstractMapsTestCamera(nb))
            # Arrays and tuples of different types holding NaN compare by their elements
            @test SMLMCore.is_same_camera(AbstractMapsTestCamera([NaN, 2.0]), AbstractMapsTestCamera(Float32[NaN32, 2]))
            big = fill(9.0, 3, 3); big[1:2, 1:2] = [NaN 1.0; 2.0 -0.0]
            @test SMLMCore.is_same_camera(AbstractMapsTestCamera([NaN 1.0; 2.0 0.0]), AbstractMapsTestCamera(view(big, 1:2, 1:2)))
            @test !SMLMCore.is_same_camera(AbstractMapsTestCamera([NaN 1.0; 2.0 0.5]), AbstractMapsTestCamera(view(big, 1:2, 1:2)))
            @test SMLMCore.is_same_camera(TupleTestCamera((NaN, 1)), TupleTestCamera((NaN32, 1.0)))
            @test !SMLMCore.is_same_camera(TupleTestCamera((NaN, 1)), TupleTestCamera((NaN, 2)))

            # A camera in a cycle (it lists itself) compares without overflowing the stack
            @test SMLMCore.is_same_camera(self_listing_camera(), self_listing_camera())
            s_l1 = BasicSMLD(em, self_listing_camera(), 1, 1, Dict{String,Any}())
            s_l2 = BasicSMLD(em, self_listing_camera(), 1, 1, Dict{String,Any}())
            @test length(cat_smld(s_l1, s_l2).emitters) == 2
            @test length(merge_smld(s_l1, s_l2; adjust_frames=true).emitters) == 2
            # A list met again beside a different list is compared, not taken as a revisit
            ca = self_listing_camera(); push!(ca.cameras, ca)
            cb = self_listing_camera(); push!(cb.cameras, ListingTestCamera([0.0, 0.1], [0.0, 0.1], Any[1.0]))
            @test !SMLMCore.is_same_camera(ca, cb)
            @test SMLMCore.is_same_camera(SelfTestCamera([0.0, 0.1]), SelfTestCamera([0.0, 0.1]))
            @test !SMLMCore.is_same_camera(SelfTestCamera([0.0, 0.1]), SelfTestCamera([0.0, 0.2]))

            # A mutable object without == (an instrument handle) matches only itself
            inst = TestInstrument("A")
            @test SMLMCore.is_same_camera(InstrumentTestCamera(e2, e2, inst), InstrumentTestCamera(copy(e2), copy(e2), inst))
            @test !SMLMCore.is_same_camera(InstrumentTestCamera(e2, e2, inst), InstrumentTestCamera(e2, e2, TestInstrument("A")))

            # A field whose == returns missing is compared by its fields
            @test SMLMCore.is_same_camera(MissingEqTestCamera(MissingEqSetting([1.0])), MissingEqTestCamera(MissingEqSetting([1.0])))
            @test !SMLMCore.is_same_camera(MissingEqTestCamera(MissingEqSetting([1.0])), MissingEqTestCamera(MissingEqSetting([2.0])))
        end

        @testset "Metadata Handling" begin
            smld1 = create_test_smld(1:2)
            smld1.metadata["key1"] = "value1"
            
            smld2 = create_test_smld(3:4)
            smld2.metadata["key2"] = "value2"
            
            result = cat_smld(smld1, smld2)
            @test haskey(result.metadata, "key1")
            @test haskey(result.metadata, "concatenated_from")
            @test result.metadata["concatenated_from"] == 2
        end

        @testset "Empty and Single SMLD" begin
            # Test concatenating empty vector of SMLDs
            @test_throws ErrorException cat_smld(SMLD[])
            
            # Create a test SMLD
            cam = IdealCamera(1:512, 1:512, 0.1)
            emitters = [
                Emitter2DFit{Float64}(1.0, 2.0, 1000.0, 10.0, 0.01, 0.01, 50.0, 2.0, frame=1)
            ]
            smld = BasicSMLD(emitters, cam, 1, 1, Dict{String,Any}())
            
            # Test single SMLD
            result = cat_smld([smld])
            @test length(result.emitters) == 1
            
            # Test concatenation with empty emitters but valid SMLD
            empty_emitters = Emitter2DFit{Float64}[]
            empty_smld = BasicSMLD(empty_emitters, cam, 0, 1, Dict{String,Any}())
            result = cat_smld([smld, empty_smld])
            @test length(result.emitters) == 1

            # Varargs form with an empty SMLD
            smld2 = create_test_smld(1:2)
            result = cat_smld(smld2, empty_smld)
            @test length(result.emitters) == 2
            @test result.n_frames == 2
        end
    end

    @testset "merge_smld" begin
        @testset "Basic Merging" begin
            smld1 = create_test_smld(1:2, 1)
            smld2 = create_test_smld(1:2, 2)
            
            # Test without adjustments
            result = merge_smld(smld1, smld2)
            @test length(result.emitters) == 4
            @test result.n_frames == 2
            @test result.n_datasets == 2
            
            # Test with frame adjustment
            result = merge_smld(smld1, smld2, adjust_frames=true)
            @test result.n_frames == 4
            @test result.emitters[3].frame == 3  # Should be adjusted
            
            # Test with dataset adjustment. smld2 declares 2 datasets (its emitters are in
            # dataset 2), so it moves by smld1's 1 dataset: datasets 1 and 3 of 3.
            result = merge_smld(smld1, smld2, adjust_datasets=true)
            @test result.n_datasets == 3
            @test sort(unique(e.dataset for e in result.emitters)) == [1, 3]
        end

        @testset "Renumbering by Running Totals, Inputs Unchanged" begin
            cam = IdealCamera(1:512, 1:512, 0.1)
            mk(fd, nf, nd) = BasicSMLD(
                [Emitter2DFit{Float64}(1.0, 2.0, 1000.0, 10.0, 0.01, 0.01, 50.0, 2.0,
                    frame=f, dataset=d, id=i) for (i, (f, d)) in enumerate(fd)],
                cam, nf, nd, Dict{String,Any}())
            numbers(s) = [(e.frame, e.dataset) for e in s.emitters]
            a = mk([(1, 1), (10, 2)], 10, 2)            # 2 datasets of 10 frames
            b = mk([(1, 1), (5, 2), (5, 3)], 5, 3)      # 3 datasets of 5 frames
            c = mk([(2, 1)], 4, 1)
            a0, b0, c0 = numbers(a), numbers(b), numbers(c)

            m = merge_smld([a, b, c]; adjust_frames=true, adjust_datasets=true)
            @test numbers(m) == [(1, 1), (10, 2),
                (11, 3), (15, 4), (15, 5),              # b: frames + 10, datasets + 2
                (17, 6)]                                # c: frames + 15, datasets + 5
            @test m.n_frames == 19
            @test m.n_datasets == 6
            @test numbers(a) == a0 && numbers(b) == b0 && numbers(c) == c0

            # Merging again gives the same result and leaves the first result unchanged
            m0 = numbers(m)
            m2 = merge_smld([a, b, c]; adjust_frames=true, adjust_datasets=true)
            @test numbers(m2) == m0
            @test numbers(m) == m0

            # Only one kind of renumbering
            mf = merge_smld(a, b; adjust_frames=true)
            @test numbers(mf) == [(1, 1), (10, 2), (11, 1), (15, 2), (15, 3)]
            @test mf.n_frames == 15 && mf.n_datasets == 3
            md = merge_smld(a, b; adjust_datasets=true)
            @test numbers(md) == [(1, 1), (10, 2), (1, 3), (5, 4), (5, 5)]
            @test md.n_frames == 10 && md.n_datasets == 5
            @test numbers(a) == a0 && numbers(b) == b0

            # Without renumbering nothing is copied or changed
            mn = merge_smld(a, b)
            @test numbers(mn) == [a0; b0]
            @test mn.n_frames == 10 && mn.n_datasets == 3

            # A later input that lists one emitter object several times: each entry moves once
            s = mk([(1, 1), (2, 1)], 2, 1)
            twice = cat_smld(s, s)                       # entries 1 and 3 are one object
            @test twice.emitters[1] === twice.emitters[3]
            m = merge_smld(a, twice; adjust_frames=true, adjust_datasets=true)
            @test numbers(m)[3:end] == [(11, 3), (12, 3), (11, 3), (12, 3)]
            @test m.emitters[3] !== m.emitters[5]
            boot = BasicSMLD(s.emitters[[1, 1, 2]], cam, 2, 1, Dict{String,Any}())
            m = merge_smld(a, boot; adjust_datasets=true)
            @test [e.dataset for e in m.emitters[3:end]] == [3, 3, 3]
            @test m.n_datasets == 3
            @test numbers(s) == [(1, 1), (2, 1)]
        end

        @testset "Renumbering Other Emitter Types" begin
            cam = IdealCamera(1:16, 1:16, 0.1)
            mk_int(nf) = BasicSMLD([Emitter2DFit{Float64}(1.0, 2.0, 1000.0, 10.0, 0.01, 0.01, 50.0, 2.0,
                frame=1)], cam, nf, 1, Dict{String,Any}())
            sm(v, nf) = BasicSMLD(v, cam, nf, 1, Dict{String,Any}())
            # Each case is its own testset, so an error in one does not skip the others
            @testset "Immutable emitters, Int32 numbers" begin
                mkimm(fd, nf, nd) = BasicSMLD([ImmutableTestEmitter(1.0, 2.0, f, d) for (f, d) in fd],
                    cam, nf, nd, Dict{String,Any}())
                m = merge_smld(mkimm([(1, 1)], 5, 2), mkimm([(1, 1), (3, 2)], 5, 2);
                    adjust_frames=true, adjust_datasets=true)
                @test [(e.frame, e.dataset) for e in m.emitters] == [(1, 1), (6, 3), (8, 4)]
                @test eltype(m.emitters) == ImmutableTestEmitter
            end
            @testset "Numbers as properties only" begin
                # copied, then set through the properties
                p1 = BasicSMLD([PropertyTestEmitter(1.0, 2.0, 1, 1)], cam, 4, 1, Dict{String,Any}())
                p2 = BasicSMLD([PropertyTestEmitter(1.0, 2.0, 2, 1)], cam, 4, 1, Dict{String,Any}())
                m = merge_smld(p1, p2; adjust_frames=true, adjust_datasets=true)
                @test [(e.frame, e.dataset) for e in m.emitters] == [(1, 1), (6, 2)]
                @test (p2.emitters[1].frame, p2.emitters[1].dataset) == (2, 1)
            end

            @testset "Only the requested numbers are read or written" begin
                m = merge_smld(sm([FrameOnlyMutable(1.0, 1)], 10), sm([FrameOnlyMutable(1.0, 2)], 10); adjust_frames=true)
                @test [e.frame for e in m.emitters] == [1, 12]
                m = merge_smld(sm([FrameOnlyImmutable(1.0, 1)], 10), sm([FrameOnlyImmutable(1.0, 2)], 10); adjust_frames=true)
                @test [e.frame for e in m.emitters] == [1, 12]
                @test_throws ArgumentError merge_smld(sm([FrameOnlyImmutable(1.0, 1)], 10),
                    sm([FrameOnlyImmutable(1.0, 2)], 10); adjust_datasets=true)
                m = merge_smld(sm([MaybeDatasetEmitter(1, nothing)], 10), sm([MaybeDatasetEmitter(2, nothing)], 10);
                    adjust_frames=true)
                @test [(e.frame, e.dataset) for e in m.emitters] == [(1, nothing), (12, nothing)]
            end

            @testset "A type's own setter runs" begin
                # so a derived field stays in step
                t2 = TimedTestEmitter(2, 1, 0.02)
                m = merge_smld(sm([TimedTestEmitter(1, 1, 0.01)], 10), sm([t2], 10); adjust_frames=true)
                @test (m.emitters[2].frame, m.emitters[2].t) == (12, 0.12)
                @test (t2.frame, t2.t) == (2, 0.02)
            end

            @testset "Mutable emitter with an object field, defined or not" begin
                # rebuilt from its fields, so the object stays shared, as in 0.1.0; unset stays unset
                m = merge_smld(sm([ExtraTestEmitter(1, 1)], 10), sm([ExtraTestEmitter(2, 1)], 10); adjust_frames=true)
                @test m.emitters[2].frame == 12 && !isdefined(m.emitters[2], :extra)
                v = [1.0]
                in2 = ExtraTestEmitter(2, 1, v)
                m = merge_smld(sm([ExtraTestEmitter(1, 1, [0.0])], 10), sm([in2], 10); adjust_frames=true)
                @test m.emitters[2].frame == 12 && m.emitters[2].extra === v && in2.frame == 2
                @test m.emitters[2] !== in2
            end

            @testset "Objects shared by many emitters are not copied" begin
                # 50 emitters holding one 8 MB array: a deep copy each would allocate 400 MB
                big_v = zeros(10^6)
                mkx(f) = sm([ExtraTestEmitter(f, 1, big_v) for _ in 1:50], 10)
                a, b = mkx(1), mkx(2)
                merge_smld(a, b; adjust_frames=true)
                @test @allocated(merge_smld(a, b; adjust_frames=true)) < 10^6
                @test all(e -> e.extra === big_v, merge_smld(a, b; adjust_frames=true).emitters)
            end

            @testset "Input vector of abstract element type" begin
                ab = AbstractSMLD[mk_int(10), mk_int(10)]
                @test [e.frame for e in merge_smld(ab; adjust_frames=true).emitters] == [1, 11]
            end

            @testset "Immutable emitter, number with no move not read" begin
                # dataset = nothing
                im1 = sm([ImmutableMaybeDataset(1, nothing)], 10)
                m = merge_smld(im1, sm([ImmutableMaybeDataset(2, nothing)], 10); adjust_frames=true)
                @test [(e.frame, e.dataset) for e in m.emitters] == [(1, nothing), (12, nothing)]
            end

            @testset "Immutable emitter with fields left unset" begin
                # a trailing field left unset stays unset; one that is set stays shared with the input
                m = merge_smld(sm([ImmutableExtraEmitter(1, 1)], 10), sm([ImmutableExtraEmitter(2, 1)], 10);
                    adjust_frames=true, adjust_datasets=true)
                @test (m.emitters[2].frame, m.emitters[2].dataset) == (12, 2)
                @test !isdefined(m.emitters[2], :extra)
                v = [1.0]
                m = merge_smld(sm([ImmutableExtraEmitter(1, 1, [0.0])], 10), sm([ImmutableExtraEmitter(2, 1, v)], 10);
                    adjust_frames=true)
                @test m.emitters[2].frame == 12 && m.emitters[2].extra === v
                # A move of a number the emitter leaves unset throws; a set one moves
                @test_throws ArgumentError merge_smld(sm([LateNumbersEmitter([0.0], 1, 1)], 10),
                    sm([LateNumbersEmitter()], 10); adjust_frames=true)
                @test_throws ArgumentError merge_smld(sm([LateNumbersEmitter([0.0], 1, 1)], 10),
                    sm([LateNumbersEmitter()], 10); adjust_datasets=true)
                m = merge_smld(sm([LateNumbersEmitter([0.0], 1, 1)], 10), sm([LateNumbersEmitter([0.0], 2, 1)], 10);
                    adjust_frames=true, adjust_datasets=true)
                @test (m.emitters[2].frame, m.emitters[2].dataset) == (12, 2)
            end

            @testset "SMLD counts of type $C, three inputs" for C in (Int32, UInt)
                sc(f) = CountTestSMLD([Emitter2DFit{Float64}(1.0, 2.0, 1000.0, 10.0, 0.01, 0.01, 50.0, 2.0,
                    frame=f)], cam, C(10), C(1), Dict{String,Any}())
                m = merge_smld(sc(1), sc(2), sc(3); adjust_frames=true, adjust_datasets=true)
                @test [(e.frame, e.dataset) for e in m.emitters] == [(1, 1), (12, 2), (23, 3)]
                @test (m.n_frames, m.n_datasets) == (30, 3)
                @test m.n_frames isa C
            end
        end

        @testset "Metadata Handling" begin
            smld1 = create_test_smld(1:2)
            smld2 = create_test_smld(3:4)
            
            smld1.metadata["unique1"] = "value1"
            smld2.metadata["unique2"] = "value2"
            
            result = merge_smld(smld1, smld2)
            @test haskey(result.metadata, "unique1")
            @test haskey(result.metadata, "merged_from")
            @test haskey(result.metadata, "frame_adjustment")
            @test result.metadata["merged_from"] == 2
        end

        @testset "Error Cases" begin
            smld1 = create_test_smld(1:2)
            # Create SMLD with different camera
            cam2 = IdealCamera(1:256, 1:256, 0.1)
            emitters2 = [
                Emitter2DFit{Float64}(1.0, 2.0, 1000.0, 10.0, 0.01, 0.01, 50.0, 2.0)
            ]
            smld2 = BasicSMLD(emitters2, cam2, 1, 1, Dict{String,Any}())
            
            # Should error on different cameras
            @test_throws ErrorException merge_smld(smld1, smld2)

            # Test empty input
            @test_throws ErrorException merge_smld(SMLD[])
        end
    end

    @testset "One input gives a new SMLD with the usual metadata" begin
        s = create_test_smld(1:3)
        s.metadata["sample"] = "A"
        keys_before = sort(collect(keys(s.metadata)))

        for c in (cat_smld([s]), cat_smld(s))
            @test c !== s
            @test c isa typeof(s)
            @test c.emitters == s.emitters && c.emitters !== s.emitters
            @test c.camera === s.camera
            @test (c.n_frames, c.n_datasets) == (s.n_frames, s.n_datasets)
            @test c.metadata["concatenated_from"] == 1
            @test c.metadata["sample"] == "A"
        end

        for m in (merge_smld([s]), merge_smld(s))
            @test m !== s
            @test m.emitters == s.emitters && m.emitters !== s.emitters
            @test m.metadata["merged_from"] == 1
            @test m.metadata["frame_adjustment"] == false
            @test m.metadata["dataset_adjustment"] == false
        end
        m = merge_smld([s]; adjust_frames = true, adjust_datasets = true)
        @test m !== s
        @test m.metadata["frame_adjustment"] == true
        @test m.metadata["dataset_adjustment"] == true
        @test (m.n_frames, m.n_datasets) == (s.n_frames, s.n_datasets)
        @test [e.frame for e in m.emitters] == [e.frame for e in s.emitters]

        # The input is unchanged: no metadata key added, and growing the result's emitter
        # vector does not grow the input's
        @test sort(collect(keys(s.metadata))) == keys_before
        c = cat_smld([s])
        push!(c.emitters, Emitter2DFit{Float64}(9.0, 9.0, 1.0, 1.0, 0.1, 0.1, 1.0, 1.0))
        @test length(s.emitters) == 3
    end
end

# A custom data set whose counts are BigInts, and a mutable emitter whose frame is a property
# held in a vector: merge_smld converted every count to Int before checking whether it
# renumbers (an InexactError beyond typemax(Int)), and renumbering wrote the new frame through
# a vector shared with the input emitter.
struct BigCountSMLD{E} <: SMLMCore.AbstractSMLD
    emitters::Vector{E}
    camera::SMLMCore.AbstractCamera
    n_frames::BigInt
    n_datasets::BigInt
    metadata::Dict{String,Any}
end
mutable struct StoredFrameEmitter <: SMLMCore.AbstractEmitter
    x::Float64
    y::Float64
    store::Vector{Int}
    dataset::Int
end
Base.getproperty(e::StoredFrameEmitter, s::Symbol) =
    s === :frame ? getfield(e, :store)[1] : getfield(e, s)
Base.setproperty!(e::StoredFrameEmitter, s::Symbol, v) =
    s === :frame ? (getfield(e, :store)[1] = v) : setfield!(e, s, v)

@testset "merge_smld with large counts and property-held frames" begin
    cam = IdealCamera(64, 64, 0.1)
    e = Emitter2DFit{Float64}(1.0, 1.0, 1000.0, 10.0, 0.01, 0.01, 50.0, 2.0)
    huge = big(typemax(Int)) + 1
    b = BigCountSMLD([e], cam, big(1), huge, Dict{String,Any}())
    m = merge_smld(b, b)
    @test m.n_datasets == huge && m.n_frames == 1
    m = merge_smld(b, b; adjust_frames = true)
    @test [x.frame for x in m.emitters] == [1, 2] && m.n_frames == 2
    # A dataset number beyond Int does not fit the emitters' Int field
    @test_throws InexactError merge_smld(b, b; adjust_datasets = true)

    mk() = BasicSMLD([StoredFrameEmitter(1.0, 1.0, [1], 1), StoredFrameEmitter(2.0, 2.0, [2], 1)],
                     cam, 2, 1, Dict{String,Any}())
    a, c = mk(), mk()
    m = merge_smld(a, c; adjust_frames = true)
    @test [x.frame for x in m.emitters] == [1, 2, 3, 4]
    @test [x.frame for x in c.emitters] == [1, 2]
    @test [x.frame for x in a.emitters] == [1, 2]
end

# Counts of any integer type in one SMLD type; emitters numbered in BigInt; a setter that stores
# without converting; an immutable emitter whose frame is a property held in a vector
struct AnyCountSMLD{E} <: SMLMCore.AbstractSMLD
    emitters::Vector{E}
    camera::SMLMCore.AbstractCamera
    n_frames::Integer
    n_datasets::Integer
    metadata::Dict{String,Any}
end
mutable struct BigNumberEmitter <: SMLMCore.AbstractEmitter
    frame::BigInt
    dataset::BigInt
end
mutable struct ForwardSetterEmitter <: SMLMCore.AbstractEmitter
    frame::Int
    dataset::Int
end
Base.setproperty!(e::ForwardSetterEmitter, s::Symbol, v) = setfield!(e, s, v)
struct StoredFrameImmutable <: SMLMCore.AbstractEmitter
    store::Vector{Int}
    dataset::Int
end
Base.getproperty(e::StoredFrameImmutable, s::Symbol) =
    s === :frame ? getfield(e, :store)[1] : getfield(e, s)
Base.setproperty!(e::StoredFrameImmutable, s::Symbol, v) =
    s === :frame ? (getfield(e, :store)[1] = v) : setfield!(e, s, v)
Base.propertynames(::StoredFrameImmutable) = (:store, :dataset, :frame)

@testset "merge_smld offsets never wrap, and moved numbers keep their type" begin
    cam = IdealCamera(64, 64, 0.1)
    fe(f) = Emitter2DFit{Float64}(1.0, 1.0, 1000.0, 10.0, 0.01, 0.01, 50.0, 2.0; frame = f)
    any_s(f, nf) = AnyCountSMLD([fe(f)], cam, nf, 1, Dict{String,Any}())

    # Counts of different widths: the sum is taken in Int or wider, never in UInt8
    m = merge_smld(any_s(1, UInt8(200)), any_s(1, UInt8(100)), any_s(1, big(1)); adjust_frames = true)
    @test [e.frame for e in m.emitters] == [1, 201, 301] && m.n_frames == 301

    # A sum or a moved number that does not fit throws instead of wrapping
    @test_throws OverflowError merge_smld(any_s(1, typemax(Int)), any_s(1, 1), any_s(1, 1);
                                          adjust_frames = true)
    @test_throws OverflowError merge_smld(any_s(1, typemax(Int)), any_s(typemax(Int), 1);
                                          adjust_frames = true)
    c32(f, n) = CountTestSMLD([fe(f)], cam, Int32(n), Int32(1), Dict{String,Any}())
    @test_throws InexactError merge_smld(c32(1, typemax(Int32)), c32(1, 10); adjust_frames = true)

    # A wide offset moves wide numbers: the second input's dataset is 2^64 + 1
    bn(d) = AnyCountSMLD([BigNumberEmitter(1, d)], cam, 1, big(2)^64, Dict{String,Any}())
    m = merge_smld(bn(1), bn(1); adjust_datasets = true)
    @test [e.dataset for e in m.emitters] == [1, big(2)^64 + 1]
    @test m.n_datasets == big(2)^65

    # A setter that stores without converting gets the number in its own type
    fs(f) = CountTestSMLD([ForwardSetterEmitter(f, 1)], cam, UInt(1), UInt(1), Dict{String,Any}())
    m = merge_smld(fs(1), fs(1); adjust_frames = true, adjust_datasets = true)
    @test [(e.frame, e.dataset) for e in m.emitters] == [(1, 1), (2, 2)]

    # An immutable emitter must hold its frame as a field: one that keeps it elsewhere is
    # refused, as in 0.1.0, and the input is unchanged
    im(f) = BasicSMLD([StoredFrameImmutable([f], 1)], cam, 5, 1, Dict{String,Any}())
    a, b = im(1), im(2)
    @test_throws ArgumentError merge_smld(a, b; adjust_frames = true)
    @test b.emitters[1].frame == 2
end

# A frame read through a getter that differs from the stored field; float frames; a setter that
# moves the dataset with the frame; a cache field left unset; a frame field of abstract type
mutable struct SentinelFrameEmitter <: SMLMCore.AbstractEmitter
    frame::Int              # 0: the frame is source_frame
    source_frame::Int
    dataset::Int
end
Base.getproperty(e::SentinelFrameEmitter, s::Symbol) =
    s === :frame && getfield(e, :frame) == 0 ? getfield(e, :source_frame) : getfield(e, s)
# A mutable type with its own getter and a float frame, which would hold an infinite moved frame
mutable struct GetterFloatFrame <: SMLMCore.AbstractEmitter
    frame::Float64
    dataset::Int
end
Base.getproperty(e::GetterFloatFrame, s::Symbol) = getfield(e, s)
mutable struct FloatFrameEmitter <: SMLMCore.AbstractEmitter
    frame::Float32
    dataset::Int
end
mutable struct AcquisitionEmitter <: SMLMCore.AbstractEmitter
    frame::Int
    dataset::Int            # one acquisition per 10 frames, kept in step by the setter
end
function Base.setproperty!(e::AcquisitionEmitter, s::Symbol, v)
    s === :frame && setfield!(e, :dataset,
        getfield(e, :dataset) + fld(v - 1, 10) - fld(getfield(e, :frame) - 1, 10))
    return setfield!(e, s, convert(Int, v))
end
mutable struct CachedModelEmitter <: SMLMCore.AbstractEmitter
    frame::Int
    dataset::Int
    model::Vector{Float64}
    cache::Vector{Float64}
    CachedModelEmitter(f, d, m) = new(f, d, m)
end
mutable struct AbstractFrameEmitter <: SMLMCore.AbstractEmitter
    frame::Integer
    dataset::Int
end

@testset "merge_smld moves each number once, from its public value" begin
    cam = IdealCamera(64, 64, 0.1)
    sm(v, nf, nd = 1) = BasicSMLD(v, cam, nf, nd, Dict{String,Any}())

    # The moved frame starts from e.frame, as in 0.1.0, not from the stored field
    m = merge_smld(sm([SentinelFrameEmitter(1, 0, 1)], 10), sm([SentinelFrameEmitter(0, 7, 1)], 10);
                   adjust_frames = true)
    @test m.emitters[2].frame == 17

    # A float frame moves only when it holds the result exactly
    m = merge_smld(sm([FloatFrameEmitter(1f0, 1)], 10), sm([FloatFrameEmitter(3f0, 1)], 10);
                   adjust_frames = true)
    @test m.emitters[2].frame === 13f0
    @test_throws InexactError merge_smld(sm([FloatFrameEmitter(2f0^24, 1)], 2^24),
                                         sm([FloatFrameEmitter(1f0, 1)], 1); adjust_frames = true)

    # A setter that changes the other number is outside the interface: the copy is moved through
    # the setters as 0.1.0 moved it (the frame set first, then the dataset read and set), and the
    # input is unchanged
    b = sm([AcquisitionEmitter(1, 2)], 10, 2)
    m = merge_smld(sm([AcquisitionEmitter(1, 1)], 10, 1), b; adjust_frames = true, adjust_datasets = true)
    @test (m.emitters[2].frame, m.emitters[2].dataset) == (11, 4)
    @test (b.emitters[1].frame, b.emitters[1].dataset) == (1, 2)

    # A cache left unset stays unset, and the shared model is not copied
    model = zeros(10^6)
    mk(f) = sm([CachedModelEmitter(f, 1, model) for _ in 1:5], 10)
    a, b = mk(1), mk(2)
    merge_smld(a, b; adjust_frames = true)
    @test @allocated(merge_smld(a, b; adjust_frames = true)) < 10^6
    m = merge_smld(a, b; adjust_frames = true)
    @test all(e -> e.model === model && !isdefined(e, :cache), m.emitters)
    @test [e.frame for e in m.emitters] == [fill(1, 5); fill(12, 5)]

    # A field of abstract type takes the moved value as it is, as in 0.1.0
    m = merge_smld(sm([AbstractFrameEmitter(UInt8(1), 1)], 10), sm([AbstractFrameEmitter(UInt8(250), 1)], 10);
                   adjust_frames = true)
    @test m.emitters[2].frame == 260

    # A moved number that overflows throws, though the counts' sum fits
    fe(f) = Emitter2DFit{Float64}(1.0, 1.0, 1000.0, 10.0, 0.01, 0.01, 50.0, 2.0; frame = f)
    @test_throws OverflowError merge_smld(sm([fe(1)], 10), sm([fe(typemax(Int) - 5)], 10);
                                          adjust_frames = true)
    # A sum of counts that overflows throws, though no emitter moves
    empty_s(nf) = BasicSMLD(Emitter2DFit{Float64}[], cam, nf, 1, Dict{String,Any}())
    @test_throws OverflowError merge_smld(empty_s(typemax(Int)), empty_s(1); adjust_frames = true)

    # A mutable type with no frame throws getproperty's error, as in 0.1.0
    e2 = BasicSMLD([Emitter2D{Float64}(1.0, 1.0, 1000.0)], cam, 1, 1)
    err = try
        merge_smld(e2, e2; adjust_frames = true); nothing
    catch ex
        ex
    end
    @test err isa Exception && !(err isa ArgumentError) && occursin("frame", sprint(showerror, err))
    # exactly getproperty's error: a FieldError from Julia 1.12, an ErrorException before
    @test err isa (isdefined(Core, :FieldError) ? getfield(Core, :FieldError) : ErrorException)
end

# An immutable emitter storing frames from 0 behind a getter from 1; a mutable one whose frame
# field may be unset behind a getter; a setter that moves the frame with the dataset; float
# counts; const fields; a setter that stores as given
struct ZeroBasedFrameEmitter <: SMLMCore.AbstractEmitter
    frame::Int
    dataset::Int
end
Base.getproperty(e::ZeroBasedFrameEmitter, s::Symbol) =
    s === :frame ? getfield(e, :frame) + 1 : getfield(e, s)
mutable struct UnsetFrameEmitter <: SMLMCore.AbstractEmitter
    frame::Integer
    source_frame::Int
    dataset::Int
    UnsetFrameEmitter(s, d) = (e = new(); setfield!(e, :source_frame, s); setfield!(e, :dataset, d); e)
end
Base.getproperty(e::UnsetFrameEmitter, s::Symbol) =
    s === :frame && !isdefined(e, :frame) ? getfield(e, :source_frame) : getfield(e, s)
mutable struct DatasetCoupledEmitter <: SMLMCore.AbstractEmitter
    frame::Int
    dataset::Int            # ten frames per dataset, kept in step by the setter
end
function Base.setproperty!(e::DatasetCoupledEmitter, s::Symbol, v)
    s === :dataset && setfield!(e, :frame, getfield(e, :frame) + 10 * (v - getfield(e, :dataset)))
    return setfield!(e, s, convert(Int, v))
end
struct FloatCountSMLD{E} <: SMLMCore.AbstractSMLD
    emitters::Vector{E}
    camera::SMLMCore.AbstractCamera
    n_frames::Float32
    n_datasets::Float32
    metadata::Dict{String,Any}
end
mutable struct ConstModelEmitter <: SMLMCore.AbstractEmitter
    frame::Int
    dataset::Int
    const model::Vector{Float64}
    cache::Vector{Float64}
    ConstModelEmitter(f, d, m) = new(f, d, m)
end
mutable struct ConstFrameEmitter <: SMLMCore.AbstractEmitter
    const frame::Int
    dataset::Int
    model::Vector{Float64}
end
mutable struct NarrowSetterEmitter <: SMLMCore.AbstractEmitter
    frame::Int32
    dataset::Int32
end
Base.setproperty!(e::NarrowSetterEmitter, s::Symbol, v) = setfield!(e, s, v)

@testset "merge_smld renumbers as 0.1.0 read the numbers" begin
    cam = IdealCamera(64, 64, 0.1)
    sm(v, nf, nd = 1) = BasicSMLD(v, cam, nf, nd, Dict{String,Any}())

    # An immutable type moves its stored field, as 0.1.0 did: public frames 1 and 2
    m = merge_smld(sm([ZeroBasedFrameEmitter(0, 1)], 1), sm([ZeroBasedFrameEmitter(0, 1)], 1);
                   adjust_frames = true)
    @test [e.frame for e in m.emitters] == [1, 2]

    # A mutable type moves e.frame, even when its field is unset behind the getter
    m = merge_smld(sm([UnsetFrameEmitter(1, 1)], 10), sm([UnsetFrameEmitter(7, 1)], 10); adjust_frames = true)
    @test m.emitters[2].frame == 17

    # A float field must hold the moved number exactly
    m = merge_smld(sm([FloatFrameEmitter(1f0, 1)], 2^24 + 1), sm([FloatFrameEmitter(1f0, 1)], 1);
                   adjust_frames = true)
    @test m.emitters[2].frame === Float32(2^24 + 2)               # exact, though 2^24 + 1 is not

    # A setter that changes the other number changes only the copy
    for E in (AcquisitionEmitter, DatasetCoupledEmitter)
        a = sm([E(1, 1)], 10, 1)
        merge_smld(a, a; adjust_frames = true, adjust_datasets = true)
        @test (a.emitters[1].frame, a.emitters[1].dataset) == (1, 1)
    end

    # Float counts move whole numbers exactly, and a total the counts' type cannot hold throws
    fe(f) = Emitter2DFit{Float64}(1.0, 1.0, 1000.0, 10.0, 0.01, 0.01, 50.0, 2.0; frame = f)
    fc(f, nf) = FloatCountSMLD([fe(f)], cam, Float32(nf), 1f0, Dict{String,Any}())
    m = merge_smld(fc(1, 10), fc(1, 10); adjust_frames = true)
    @test [e.frame for e in m.emitters] == [1, 11] && m.n_frames === 20f0
    @test_throws InexactError merge_smld(fc(2^24, 2^24), fc(1, 1); adjust_frames = true)

    # const fields: the model stays shared and an unset cache unset; a const frame is moved at
    # construction
    model = zeros(4)
    m = merge_smld(sm([ConstModelEmitter(1, 1, model)], 10), sm([ConstModelEmitter(2, 1, model)], 10);
                   adjust_frames = true)
    @test m.emitters[2].frame == 12 && m.emitters[2].model === model && !isdefined(m.emitters[2], :cache)
    m = merge_smld(sm([ConstFrameEmitter(1, 1, model)], 10), sm([ConstFrameEmitter(2, 1, model)], 10);
                   adjust_frames = true)
    @test m.emitters[2].frame == 12 && m.emitters[2].model === model

    # A setter that stores without converting is given 0.1.0's sum, and its error is the result,
    # as in 0.1.0
    @test_throws TypeError merge_smld(sm([NarrowSetterEmitter(1, 1)], 10), sm([NarrowSetterEmitter(1, 1)], 10);
                                      adjust_frames = true, adjust_datasets = true)
end

# A const model, an unset cache and a measurement after it; an unset frame behind a getter next
# to a const field; counts of any real type; a dataset read through an unlisted getter and
# changed by the frame setter; an unset dataset beside a setter that writes only its own field;
# a getter that fills its field on first read; a setter that clamps; a NaN frame
mutable struct HoleBeforeMeasurement <: SMLMCore.AbstractEmitter
    frame::Int
    dataset::Int
    const model::Vector{Int}
    cache::Vector{Int}
    photons::Float64
    function HoleBeforeMeasurement(f, d, m, p)
        e = new(f, d, m)
        e.photons = p
        return e
    end
end
mutable struct ConstSourceEmitter <: SMLMCore.AbstractEmitter
    const source_frame::Int
    dataset::Int
    frame::Integer
    ConstSourceEmitter(s, d) = new(s, d)
end
Base.getproperty(e::ConstSourceEmitter, s::Symbol) =
    s === :frame && !isdefined(e, :frame) ? getfield(e, :source_frame) : getfield(e, s)
struct RealCountSMLD{E} <: SMLMCore.AbstractSMLD
    emitters::Vector{E}
    camera::SMLMCore.AbstractCamera
    n_frames::Real
    n_datasets::Real
    metadata::Dict{String,Any}
end
mutable struct HiddenDatasetEmitter <: SMLMCore.AbstractEmitter
    frame::Int
    ds::Int
end
Base.getproperty(e::HiddenDatasetEmitter, s::Symbol) = s === :dataset ? getfield(e, :ds) : getfield(e, s)
Base.setproperty!(e::HiddenDatasetEmitter, s::Symbol, v) =
    s === :frame ? (setfield!(e, :ds, getfield(e, :ds) + 1); setfield!(e, :frame, v)) : setfield!(e, s, v)
mutable struct UnsetDatasetSetter <: SMLMCore.AbstractEmitter
    frame::Int
    dataset::Integer
    UnsetDatasetSetter(f) = (e = new(); setfield!(e, :frame, f); e)
end
Base.setproperty!(e::UnsetDatasetSetter, s::Symbol, v) = setfield!(e, s, convert(fieldtype(typeof(e), s), v))
mutable struct LazyFrameEmitter <: SMLMCore.AbstractEmitter
    frame::Integer
    source_frame::Int
    dataset::Int
    LazyFrameEmitter(s, d) = (e = new(); setfield!(e, :source_frame, s); setfield!(e, :dataset, d); e)
end
Base.getproperty(e::LazyFrameEmitter, s::Symbol) = s === :frame ?
    (isdefined(e, :frame) || setfield!(e, :frame, getfield(e, :source_frame)); getfield(e, :frame)) :
    getfield(e, s)
mutable struct ClampedFrameEmitter <: SMLMCore.AbstractEmitter
    frame::Int
    dataset::Int
end
Base.setproperty!(e::ClampedFrameEmitter, s::Symbol, v) =
    setfield!(e, s, s === :frame ? min(Int(v), 15) : convert(Int, v))

@testset "merge_smld keeps every set field, every count exact, and its inputs untouched" begin
    cam = IdealCamera(64, 64, 0.1)
    sm(v, nf, nd = 1) = BasicSMLD(v, cam, nf, nd, Dict{String,Any}())

    # A hole before a measurement in a type with a const field: the measurement is kept
    model = [1, 2]
    m = merge_smld(sm([HoleBeforeMeasurement(1, 1, model, 1.0)], 10),
                   sm([HoleBeforeMeasurement(1, 1, model, 4321.0)], 10); adjust_frames = true)
    @test m.emitters[2].photons == 4321.0 && m.emitters[2].frame == 11 && !isdefined(m.emitters[2], :cache)
    # an unset frame behind a getter, beside a const field, moves from the getter, as in 0.1.0
    m = merge_smld(sm([ConstSourceEmitter(1, 1)], 10), sm([ConstSourceEmitter(7, 1)], 10); adjust_frames = true)
    @test m.emitters[2].frame == 17

    # Counts compared and summed exactly, whatever their types
    fe(f) = Emitter2DFit{Float64}(1.0, 1.0, 1000.0, 10.0, 0.01, 0.01, 50.0, 2.0; frame = f)
    rc(f, nf) = RealCountSMLD([fe(f)], cam, nf, 1, Dict{String,Any}())
    m = merge_smld(rc(16_777_217, 16_777_217), rc(1, Float32(16_777_216)))
    @test m.n_frames == 16_777_217
    m = merge_smld(rc(1, Float32(2^24)), rc(1, 1//1); adjust_frames = true)
    @test m.n_frames == 2^24 + 1 && m.emitters[2].frame == 2^24 + 1

    # A setter that changes the other number changes only the copy, also through an unlisted
    # getter, and also when only datasets move
    a = sm([HiddenDatasetEmitter(1, 1)], 10)
    merge_smld(a, a; adjust_frames = true)
    @test (a.emitters[1].frame, a.emitters[1].dataset) == (1, 1)
    a = sm([DatasetCoupledEmitter(1, 1)], 10, 1)
    merge_smld(a, a; adjust_datasets = true)
    @test (a.emitters[1].frame, a.emitters[1].dataset) == (1, 1)
    # an unset number the merge does not move is fine, as in 0.1.0
    m = merge_smld(sm([UnsetDatasetSetter(1)], 2), sm([UnsetDatasetSetter(1)], 2); adjust_frames = true)
    @test m.emitters[2].frame == 3
    # a setter that stores another value than the one given (a clamp) clamps only the copy
    b = sm([ClampedFrameEmitter(7, 1)], 10)
    m = merge_smld(sm([ClampedFrameEmitter(1, 1)], 10), b; adjust_frames = true)
    @test m.emitters[2].frame == 15 && b.emitters[1].frame == 7
    m = merge_smld(sm([ClampedFrameEmitter(1, 1)], 10), sm([ClampedFrameEmitter(4, 1)], 10); adjust_frames = true)
    @test m.emitters[2].frame == 14

    # A getter that fills its field on first read fills the copy's, not the input's
    lazy = LazyFrameEmitter(7, 1)
    m = merge_smld(sm([LazyFrameEmitter(1, 1)], 10), sm([lazy], 10); adjust_frames = true)
    @test m.emitters[2].frame == 17 && !isdefined(lazy, :frame)

    # A NaN frame stays NaN, as in 0.1.0
    m = merge_smld(sm([FloatFrameEmitter(1f0, 1)], 10), sm([FloatFrameEmitter(NaN32, 1)], 10); adjust_frames = true)
    @test isnan(m.emitters[2].frame)
end

# Round five: a frame read through the dataset; a setter only for Int; a frame setter that sets
# the dataset beside a dataset setter that keeps the larger; getters that write; a const frame
# beside an unset cache; a float frame; a frame read through a table
mutable struct DefaultFrameEmitter <: SMLMCore.AbstractEmitter
    dataset::Int
    frame::Int            # 0: the dataset's first frame
end
Base.getproperty(e::DefaultFrameEmitter, s::Symbol) =
    s === :frame && getfield(e, :frame) == 0 ? (getfield(e, :dataset) == 1 ? 2 : 9) : getfield(e, s)
mutable struct PackedFrameEmitter <: SMLMCore.AbstractEmitter
    frame::Int32
    dataset::Int
    time_ms::Int
end
function Base.setproperty!(e::PackedFrameEmitter, s::Symbol, v::Int)
    s === :frame && setfield!(e, :time_ms, 10v)
    return setfield!(e, s, convert(fieldtype(PackedFrameEmitter, s), v))
end
mutable struct BlockDatasetEmitter <: SMLMCore.AbstractEmitter
    frame::Int
    dataset::Int
end
function Base.setproperty!(e::BlockDatasetEmitter, s::Symbol, v)
    s === :frame || return setfield!(e, :dataset, max(getfield(e, :dataset), Int(v)))
    setfield!(e, :dataset, cld(Int(v), 1000))
    return setfield!(e, :frame, Int(v))
end
mutable struct LookedUpEmitter <: SMLMCore.AbstractEmitter
    frame::Int
    const dataset::Int
    looked_up::Bool
end
Base.getproperty(e::LookedUpEmitter, s::Symbol) =
    (s === :frame && setfield!(e, :looked_up, true); getfield(e, s))
mutable struct SeenFrameEmitter <: SMLMCore.AbstractEmitter
    frame::Int
    dataset::Int
    seen::Dict{Symbol,Int}
    extra::Vector{Int}
    SeenFrameEmitter(f, d) = new(f, d, Dict{Symbol,Int}())
end
Base.getproperty(e::SeenFrameEmitter, s::Symbol) =
    s === :frame ? (getfield(e, :seen)[:frame] = getfield(e, :frame)) : getfield(e, s)
mutable struct ConstFrameCacheEmitter <: SMLMCore.AbstractEmitter
    const frame::Int
    dataset::Int
    model::Vector{Float64}
    cache::Vector{Float64}
    ConstFrameCacheEmitter(f, d, m) = new(f, d, m)
end
mutable struct Float64FrameEmitter <: SMLMCore.AbstractEmitter
    frame::Float64
    dataset::Int
end
mutable struct TableFrameEmitter <: SMLMCore.AbstractEmitter
    index::Int
    dataset::Int
end
Base.getproperty(e::TableFrameEmitter, s::Symbol) =
    s === :frame ? (1:10)[getfield(e, :index)] : getfield(e, s)
Base.setproperty!(e::TableFrameEmitter, s::Symbol, v) =
    setfield!(e, s === :frame ? :index : s, convert(Int, v))

@testset "merge_smld isolates every getter and setter" begin
    cam = IdealCamera(64, 64, 0.1)
    sm(v, nf, nd = 1) = BasicSMLD(v, cam, nf, nd, Dict{String,Any}())

    # A frame read through the dataset moves from its public value, as in 0.1.0
    m = merge_smld(sm([DefaultFrameEmitter(1, 1)], 10), sm([DefaultFrameEmitter(1, 0)], 2);
                   adjust_frames = true, adjust_datasets = true)
    @test (m.emitters[2].frame, m.emitters[2].dataset, m.n_frames) == (12, 2, 12)

    # A setter defined only for 0.1.0's sum type is still the one that runs
    m = merge_smld(sm([PackedFrameEmitter(1, 1, 10)], 10), sm([PackedFrameEmitter(1, 1, 10)], 10);
                   adjust_frames = true)
    @test (m.emitters[2].frame, m.emitters[2].time_ms) == (11, 110)

    # A frame setter that sets the dataset sets only the copy's
    b = sm([BlockDatasetEmitter(1, 1)], 10)
    merge_smld(sm([BlockDatasetEmitter(1, 1)], 10_000), b; adjust_frames = true, adjust_datasets = true)
    @test (b.emitters[1].frame, b.emitters[1].dataset) == (1, 1)

    # A getter that writes writes only into the copy
    src = LookedUpEmitter(7, 1, false)
    m = merge_smld(sm([LookedUpEmitter(1, 1, false)], 10), sm([src], 10); adjust_frames = true)
    @test m.emitters[2].frame == 17 && !getfield(src, :looked_up)
    src = SeenFrameEmitter(7, 1)
    m = merge_smld(sm([SeenFrameEmitter(1, 1)], 10), sm([src], 10); adjust_frames = true)
    @test m.emitters[2].frame == 17 && isempty(getfield(src, :seen))

    # A const frame beside an unset trailing cache moves, sharing the model
    model = [1.0]
    src = ConstFrameCacheEmitter(7, 1, model)
    m = merge_smld(sm([ConstFrameCacheEmitter(1, 1, model)], 10), sm([src], 10); adjust_frames = true)
    @test m.emitters[2].frame == 17 && m.emitters[2].model === model && !isdefined(m.emitters[2], :cache)
    m = merge_smld(sm([ConstFrameCacheEmitter(1, 1, model)], 10), sm([src], 10); adjust_datasets = true)
    @test m.emitters[2].dataset == 2 && m.emitters[2].model === model

    # The moved number is exact at any BigFloat precision
    m = setprecision(BigFloat, 24) do
        merge_smld(sm([Float64FrameEmitter(1.0, 1)], 2^24), sm([Float64FrameEmitter(1.0, 1)], 1);
                   adjust_frames = true)
    end
    @test m.emitters[2].frame === 16_777_217.0

    # A frame read through a table moves through the type's own setter, only in the copy
    b = sm([TableFrameEmitter(7, 1)], 10)
    m = merge_smld(sm([TableFrameEmitter(1, 1)], 10), b; adjust_frames = true)
    @test getfield(m.emitters[2], :index) == 17 && getfield(b.emitters[1], :index) == 7
end

mutable struct ConstHoleThenModel <: SMLMCore.AbstractEmitter
    frame::Int
    dataset::Int
    const id::Int
    cache::Vector{Float64}
    model::Vector{Float64}
    ConstHoleThenModel(f, d, id, m) = (e = new(f, d, id); setfield!(e, :model, m); e)
end
struct NaNCountSMLD{E} <: SMLMCore.AbstractSMLD
    emitters::Vector{E}
    camera::SMLMCore.AbstractCamera
    n_frames::Float64
    n_datasets::Float64
    metadata::Dict{String,Any}
end
mutable struct NullableFloatFrame16 <: SMLMCore.AbstractEmitter
    frame::Float16
    dataset::Int
    NullableFloatFrame16(f) = new(f, 1)
end
mutable struct MissingableFrame <: SMLMCore.AbstractEmitter
    frame::Union{Missing,Float64}
    dataset::Int
end
struct MissingCountSMLD{E} <: SMLMCore.AbstractSMLD
    emitters::Vector{E}
    camera::SMLMCore.AbstractCamera
    n_frames::Union{Missing,Int}
    n_datasets::Int
    metadata::Dict{String,Any}
end
mutable struct UntypedFrame <: SMLMCore.AbstractEmitter
    frame
    dataset::Int
end

@testset "merge_smld keeps a set field after an unset one, and a NaN count in any order" begin
    cam = IdealCamera(64, 64, 0.1)
    sm(v, nf) = BasicSMLD(v, cam, nf, 1, Dict{String,Any}())
    m = merge_smld(sm([ConstHoleThenModel(1, 1, 5, [1.0])], 10), sm([ConstHoleThenModel(7, 1, 6, [2.0])], 10);
                   adjust_frames = true)
    @test m.emitters[2].frame == 17 && m.emitters[2].model == [2.0] && m.emitters[2].id == 6
    @test !isdefined(m.emitters[2], :cache)

    fe = Emitter2DFit{Float64}(1.0, 1.0, 1000.0, 10.0, 0.01, 0.01, 50.0, 2.0)
    nc(nf) = NaNCountSMLD([fe], cam, nf, 1.0, Dict{String,Any}())
    @test isnan(merge_smld(nc(10.0), nc(NaN)).n_frames)
    @test isnan(merge_smld(nc(NaN), nc(10.0)).n_frames)
    # summed when renumbering: a NaN or infinite count gives the float sum, in either order
    empty_nc(nf) = NaNCountSMLD(Emitter2DFit{Float64}[], cam, nf, 1.0, Dict{String,Any}())
    for (a, b) in ((NaN, 10.0), (10.0, NaN))
        @test isnan(merge_smld(empty_nc(a), empty_nc(b); adjust_frames = true).n_frames)
    end
    for (a, b) in ((Inf, 10.0), (10.0, Inf))
        @test merge_smld(empty_nc(a), empty_nc(b); adjust_frames = true).n_frames == Inf
    end
    # an offset from a count that is not finite moves no number, `missing` included: it throws
    ff(nf) = NaNCountSMLD([Float64FrameEmitter(2.0, 1)], cam, nf, 1.0, Dict{String,Any}())
    fm(nf) = NaNCountSMLD([MissingableFrame(missing, 1)], cam, nf, 1.0, Dict{String,Any}())
    for nf in (Inf, NaN)
        @test_throws InexactError merge_smld(ff(nf), ff(1.0); adjust_frames = true)
        @test_throws InexactError merge_smld(fm(nf), fm(1.0); adjust_frames = true)
    end
    # a Rational infinity as a count moves no number either
    rq(nf) = RealCountSMLD([MissingableFrame(missing, 1)], cam, nf, 1, Dict{String,Any}())
    @test_throws InexactError merge_smld(rq(1//0), rq(1); adjust_frames = true)
    # an unknown length (`missing` count) gives `missing`, as in 0.1.0, in any order
    mc(nf) = MissingCountSMLD(Emitter2DFit{Float64}[], cam, nf, 1, Dict{String,Any}())
    for (a, b) in ((missing, 3), (3, missing), (missing, missing))
        @test cat_smld(mc(a), mc(b)).n_frames === missing && merge_smld(mc(a), mc(b)).n_frames === missing
    end
    # a BigFloat frame moved under a lower BigFloat precision is exact or refused, never rounded
    f = setprecision(() -> BigFloat(100_000) + BigFloat(1) / 512, BigFloat, 256)
    uf(fr, nf) = RealCountSMLD([UntypedFrame(fr, 1)], cam, nf, 1, Dict{String,Any}())
    @test_throws InexactError setprecision(BigFloat, 24) do
        merge_smld(uf(1.0, 1), uf(f, 1); adjust_frames = true)
    end
    # an exact sum of fractions in a Float64 field at a low BigFloat precision
    f64(fr, nf) = RealCountSMLD([Float64FrameEmitter(fr, 1)], cam, nf, 1, Dict{String,Any}())
    m = setprecision(BigFloat, 24) do
        merge_smld(f64(1.0, Rational{BigInt}(0.1) - 1//32), f64(1/32, 1); adjust_frames = true)
    end
    @test m.emitters[2].frame === 0.1
    # at 8 bits of BigFloat too: a Float64 frame of 0.1 after a count of 0.1 is 0.2, and a
    # Float16 frame of 0.5 after a count of 2049//2 is 1025, the exact sums
    m = setprecision(BigFloat, 8) do
        merge_smld(f64(1.0, 0.1), f64(0.1, 0.1); adjust_frames = true)
    end
    @test m.emitters[2].frame === 0.2
    h16(fr, nf) = RealCountSMLD([NullableFloatFrame16(fr)], cam, nf, 1, Dict{String,Any}())
    m = setprecision(BigFloat, 8) do
        merge_smld(h16(1, 2049//2), h16(0.5, 1); adjust_frames = true)
    end
    @test m.emitters[2].frame === Float16(1025)
    # and on the path through a type's own property methods
    fs(nf) = NaNCountSMLD([SentinelFrameEmitter(1, 0, 1)], cam, nf, 1.0, Dict{String,Any}())
    @test_throws InexactError merge_smld(fs(Inf), fs(1.0); adjust_frames = true)
    # there a float frame would take an infinite or NaN value; the offset check refuses it first
    fg(nf) = NaNCountSMLD([GetterFloatFrame(1.0, 1)], cam, nf, 1.0, Dict{String,Any}())
    for nf in (Inf, NaN)
        @test_throws InexactError merge_smld(fg(nf), fg(1.0); adjust_frames = true)
    end
    # an exact fractional move does not depend on BigFloat's precision
    m = setprecision(BigFloat, 24) do
        merge_smld(ff(100_000.0), NaNCountSMLD([Float64FrameEmitter(1 + 1/512, 1)], cam, 1.0, 1.0, Dict{String,Any}());
                   adjust_frames = true)
    end
    @test m.emitters[2].frame === 100_001.001953125
    # of -0.0 and 0.0 the largest count is 0.0, as with `maximum`
    @test !signbit(merge_smld(nc(-0.0), nc(0.0)).n_frames) && !signbit(cat_smld(nc(-0.0), nc(0.0)).n_frames)
    # an infinite frame stays infinite though the offset overflows its type
    f16(f) = BasicSMLD([NullableFloatFrame16(f)], cam, 100_000, 1, Dict{String,Any}())
    @test merge_smld(f16(1), f16(-Inf16); adjust_frames = true).emitters[2].frame === -Inf16
    # a fractional count sum that the counts' type holds exactly is kept
    real_nc(nf) = RealCountSMLD(Emitter2DFit{Float64}[], cam, nf, 1, Dict{String,Any}())
    @test merge_smld(real_nc(Float16(0.5)), real_nc(2049//2); adjust_frames = true).n_frames == 1025
end

# Round six: an immutable type whose getter maps the stored frame; a setter that forwards to a
# helper typed by value, also when defined in Base; a getter that refreshes the frame when the
# dataset is read; frame fields of union and abstract types; a const frame before an unset cache
# and a set measurement
struct SentinelImmutable <: SMLMCore.AbstractEmitter
    frame::Int            # 0: frame 1
    dataset::Int
end
Base.getproperty(e::SentinelImmutable, s::Symbol) =
    s === :frame && getfield(e, :frame) == 0 ? 1 : getfield(e, s)
struct ZeroBasedEmitter <: SMLMCore.AbstractEmitter
    frame::UInt16         # zero-based
    dataset::Int
end
Base.getproperty(e::ZeroBasedEmitter, s::Symbol) =
    s === :frame ? getfield(e, :frame) + UInt16(1) : getfield(e, s)
mutable struct ForwardingSetterEmitter <: SMLMCore.AbstractEmitter
    frame::Int32
    dataset::Int
    time_ms::Int
end
Base.setproperty!(e::ForwardingSetterEmitter, s::Symbol, v) = _store_value!(e, s, v)
_store_value!(e, s, v::Int) = (s === :frame && setfield!(e, :time_ms, 10v);
                               setfield!(e, s, convert(fieldtype(typeof(e), s), v)))
_store_value!(e, s, v) = setfield!(e, s, convert(fieldtype(typeof(e), s), v))
mutable struct BaseSetterEmitter <: SMLMCore.AbstractEmitter
    frame::Int32
    dataset::Int
    time_ms::Int
end
@eval Base setproperty!(e::$BaseSetterEmitter, s::Symbol, v::Int) =
    (s === :frame && setfield!(e, :time_ms, 10v); setfield!(e, s, convert(fieldtype(typeof(e), s), v)))
mutable struct RowCacheEmitter <: SMLMCore.AbstractEmitter
    row::Int              # the imported row, read back into frame and dataset
    frame::Int
    dataset::Int
end
Base.getproperty(e::RowCacheEmitter, s::Symbol) = s === :dataset ?
    (setfield!(e, :frame, getfield(e, :row)); setfield!(e, :dataset, 1); 1) : getfield(e, s)
mutable struct MissingFrameEmitter <: SMLMCore.AbstractEmitter
    frame::Union{Missing,Int}
    dataset::Int
end
mutable struct AnyFrameEmitter <: SMLMCore.AbstractEmitter
    frame
    dataset::Int
end
mutable struct RealFrameEmitter <: SMLMCore.AbstractEmitter
    frame::Real
    dataset::Int
end
mutable struct ConstFrameHoleMeasurement <: SMLMCore.AbstractEmitter
    const frame::Int
    dataset::Int
    cache::Vector{Float64}
    photons::Float64
    ConstFrameHoleMeasurement(f, d, p) = (e = new(f, d); setfield!(e, :photons, p); e)
end
struct ImportedRow{F} <: SMLMCore.AbstractEmitter
    frame::F
    dataset::Int
end
mutable struct ConstTrailingCache <: SMLMCore.AbstractEmitter
    const frame::Int
    dataset::Int
    model::Vector{Float64}
    const cache::Vector{Float64}
    ConstTrailingCache(f, d, m) = new(f, d, m)
end
mutable struct NullableFloatFrame <: SMLMCore.AbstractEmitter
    frame::Union{Missing,Float32}
    dataset::Int
end

@testset "merge_smld calls setters as 0.1.0 did and keeps field types" begin
    cam = IdealCamera(64, 64, 0.1)
    sm(v, nf, nd = 1) = BasicSMLD(v, cam, nf, nd, Dict{String,Any}())

    # An immutable type moves its stored field whatever its getter reads, as 0.1.0 did
    m = merge_smld(sm([SentinelImmutable(1, 1)], 10), sm([SentinelImmutable(0, 1)], 10); adjust_frames = true)
    @test getfield(m.emitters[2], :frame) == 10
    m = merge_smld(sm([ZeroBasedEmitter(0, 1)], 10), sm([ZeroBasedEmitter(0, 1)], 10); adjust_frames = true)
    @test m.emitters[2].frame == 11

    # The setter is given 0.1.0's sum, so a helper typed by value runs as before
    for E in (ForwardingSetterEmitter, BaseSetterEmitter)
        m = merge_smld(sm([E(1, 1, 10)], 10), sm([E(1, 1, 10)], 10); adjust_frames = true)
        @test (m.emitters[2].frame, m.emitters[2].time_ms) == (11, 110)
    end

    # A getter that resets the frame when the dataset is read resets only the copy's
    b = sm([RowCacheEmitter(1, 1, 1)], 10, 2)
    merge_smld(sm([RowCacheEmitter(1, 1, 1)], 10, 2), b; adjust_frames = true, adjust_datasets = true)
    @test (getfield(b.emitters[1], :frame), getfield(b.emitters[1], :dataset)) == (1, 1)

    # A frame field of a union or abstract type keeps the sum's own type, as in 0.1.0
    m = merge_smld(sm([MissingFrameEmitter(1, 1)], 10), sm([MissingFrameEmitter(1, 1), MissingFrameEmitter(missing, 1)], 10);
                   adjust_frames = true)
    @test m.emitters[2].frame === 11 && m.emitters[3].frame === missing
    m = merge_smld(sm([AnyFrameEmitter(1, 1)], 10), sm([AnyFrameEmitter(1f0, 1)], 10); adjust_frames = true)
    @test m.emitters[2].frame === 11f0
    m = merge_smld(sm([RealFrameEmitter(1, 1)], 10), sm([RealFrameEmitter(1f0, 1)], 10); adjust_frames = true)
    @test m.emitters[2].frame === 11f0

    # A const frame before an unset cache and a set measurement moves, keeping both
    m = merge_smld(sm([ConstFrameHoleMeasurement(1, 1, 1.0)], 10), sm([ConstFrameHoleMeasurement(1, 1, 4321.0)], 10);
                   adjust_frames = true)
    @test (m.emitters[2].frame, m.emitters[2].photons) == (11, 4321.0) && !isdefined(m.emitters[2], :cache)
    # and a const frame before a set model and an unset trailing const cache
    model = [1.0]
    m = merge_smld(sm([ConstTrailingCache(1, 1, model)], 10), sm([ConstTrailingCache(1, 1, model)], 10);
                   adjust_frames = true)
    @test m.emitters[2].frame == 11 && m.emitters[2].model === model && !isdefined(m.emitters[2], :cache)

    # A frame field of type Missing stays missing, as in 0.1.0
    m = merge_smld(sm([ImportedRow(missing, 1)], 10), sm([ImportedRow(missing, 1)], 10); adjust_frames = true)
    @test m.emitters[2].frame === missing

    # A union field holds the sum exactly or throws an InexactError that names the type it
    # would round to
    m = merge_smld(sm([NullableFloatFrame(1f0, 1)], 10), sm([NullableFloatFrame(1f0, 1), NullableFloatFrame(missing, 1)], 10);
                   adjust_frames = true)
    @test m.emitters[2].frame === 11f0 && m.emitters[3].frame === missing
    big_s(nf) = AnyCountSMLD([NullableFloatFrame(1f0, 1)], cam, nf, 1, Dict{String,Any}())
    err = try
        merge_smld(big_s(big(2)^64), big_s(1); adjust_frames = true); nothing
    catch ex
        ex
    end
    @test err isa InexactError
    @test occursin("Float32", sprint(showerror, err))     # a union type could not be printed

    # cat_smld finds the same exact count as merge_smld
    fe = Emitter2DFit{Float64}(1.0, 1.0, 1000.0, 10.0, 0.01, 0.01, 50.0, 2.0; frame = 16_777_217)
    rc(nf) = RealCountSMLD([fe], cam, nf, 1, Dict{String,Any}())
    @test cat_smld(rc(16_777_217), rc(16_777_216f0)).n_frames == 16_777_217
    @test merge_smld(rc(16_777_217), rc(16_777_216f0)).n_frames == 16_777_217

    # A fractional count that cannot be summed exactly throws
    fc(nf) = FloatCountSMLD(Emitter2DFit{Float64}[], cam, nf, 1f0, Dict{String,Any}())
    @test_throws InexactError merge_smld(fc(0.75f0), fc(16_777_216f0); adjust_frames = true)
end

mutable struct ConstAfterHole <: SMLMCore.AbstractEmitter
    frame::Int
    cache::Vector{Float64}
    const dataset::Int
    ConstAfterHole(f) = new(f)                     # cache unset, before the const dataset
    ConstAfterHole(f, d) = new(f, Float64[], d)
end
mutable struct UnsetFrameObject <: SMLMCore.AbstractEmitter
    frame::Integer
    dataset::Int
    UnsetFrameObject(d) = (e = new(); setfield!(e, :dataset, d); e)
end
struct Int32CountSMLD{E} <: SMLMCore.AbstractSMLD
    emitters::Vector{E}
    camera::SMLMCore.AbstractCamera
    n_frames::Int32
    n_datasets::Int32
    metadata::Dict{String,Any}
end
struct FloatDatasetSMLD{E} <: SMLMCore.AbstractSMLD
    emitters::Vector{E}
    camera::SMLMCore.AbstractCamera
    n_frames::Int
    n_datasets::Float32
    metadata::Dict{String,Any}
end

@testset "merge_smld: const after a hole, an unset frame, Int32 counts, dataset count read-back" begin
    cam = IdealCamera(64, 64, 0.1)
    sm(v, nf) = BasicSMLD(v, cam, nf, 1, Dict{String,Any}())

    # with every field set, a const dataset moves through `new`
    m = merge_smld(sm([ConstAfterHole(1, 1)], 10), sm([ConstAfterHole(7, 1)], 10); adjust_datasets = true)
    @test m.emitters[2].dataset == 2
    # an unset field before a const one: deep-copied, the frame moves, the const dataset cannot
    m = merge_smld(sm([ConstAfterHole(1)], 10), sm([ConstAfterHole(7)], 10); adjust_frames = true)
    @test m.emitters[2].frame == 17 && !isdefined(m.emitters[2], :cache)
    @test_throws ArgumentError merge_smld(sm([ConstAfterHole(1)], 10), sm([ConstAfterHole(7)], 10);
                                          adjust_datasets = true)

    # an unset frame field cannot be moved
    @test_throws ArgumentError merge_smld(sm([UnsetFrameObject(1)], 10), sm([UnsetFrameObject(1)], 10);
                                          adjust_frames = true)

    # Int32 counts move numbers by an Int, so a setter for Int runs as in 0.1.0
    i32(v) = Int32CountSMLD(v, cam, Int32(10), Int32(1), Dict{String,Any}())
    m = merge_smld(i32([PackedFrameEmitter(1, 1, 10)]), i32([PackedFrameEmitter(1, 1, 10)]); adjust_frames = true)
    @test (m.emitters[2].frame, m.emitters[2].time_ms) == (11, 110)

    # a dataset count the result type cannot hold exactly throws
    fe = Emitter2DFit{Float64}(1.0, 1.0, 1000.0, 10.0, 0.01, 0.01, 50.0, 2.0)
    fd(nd) = FloatDatasetSMLD([fe], cam, 1, nd, Dict{String,Any}())
    @test_throws InexactError merge_smld(fd(Float32(2^24)), fd(1f0); adjust_datasets = true)
end
