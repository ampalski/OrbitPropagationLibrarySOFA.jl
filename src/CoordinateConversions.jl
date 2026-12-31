# This file uses routines and computations derived from software provided by
# SOFA under license (see the LICENSE); and does not itself constitute software
# provided by and/or endorsed by SOFA.

const validFrames = [:ITRF, :PEF, :TOD, :TEME, :MOD, :J2000]
function _num_frame(frame::Symbol)
    if frame == :ITRF
        return 1
    elseif frame == :PEF
        return 2
    elseif frame == :TOD || frame == :TEME
        return 3
    elseif frame == :MOD
        return 4
    else
        return 5
    end
end

"""
    pos_new = convert_pos(pos, oldFrame, newFrame, epoch)

Convert an orbital position given in `oldFrame` to `newFrame` at a given `epoch`

Allowable frames are: `:ITRF`, `:PEF`, `:TOD`, `:TEME`, `:MOD`, `:J2000`

The input value for `epoch` is the Julian Date returned in two pieces, in the 
usual SOFA manner, which is designed to preserve time resolution. The full 
Julian Date is available as a single number by adding the two components of the
vector.

# Inputs
* `pos::AbstractVector`: 3-element position vector for the given velocity, in `oldFrame`
* `oldFrame::Symbol`: The frame for the input position and velocity
* `newFrame::Symbol`: The output frame to convert the velocity to
* `epoch::JulianDate`: The Julian Date for the specified position and velocity

"""
function convert_pos(
        pos::AbstractVector{<:Real},
        oldFrame::Symbol,
        newFrame::Symbol,
        epoch::JulianDate,
    )
    if length(pos) != 3
        error("Position vectors must be of length 3")
    end
    usePos = SVector{3}(pos)
    resPos = convert_pos(usePos, oldFrame, newFrame, epoch)
    return Vector(resPos)
end
function convert_pos(
        pos::SVector{3, <:Real},
        oldFrame::Symbol,
        newFrame::Symbol,
        epoch::JulianDate,
    )
    if !(oldFrame in validFrames)
        error("Invalid source coordinate frame provided.")
    end
    oldFrameNum = _num_frame(oldFrame)
    if !(newFrame in validFrames)
        error("Invalid destination coordinate frame provided.")
    end
    newFrameNum = _num_frame(newFrame)
    T = promote_type(Float64, eltype(pos), eltype(epoch))
    usePos = SVector{3, T}(pos)
    if newFrame == oldFrame
        return usePos
    end

    if oldFrame == :TEME
        epochuse = convert_jd(epoch, :TT)
        usePos = teme2tod(usePos, epochuse)
    end

    currentFrame = oldFrameNum
    dir = newFrameNum > oldFrameNum
    ktr = 0
    while currentFrame != newFrameNum
        if currentFrame == 1
            epochuse = convert_jd(epoch, :UTC)
            usePos = itrf2pef76(usePos, epochuse)
            currentFrame = 2
        elseif currentFrame == 2 && dir
            epochuse = convert_jd(epoch, :UT1)
            usePos = pef2tod76(usePos, epochuse)
            currentFrame = 3
        elseif currentFrame == 2
            epochuse = convert_jd(epoch, :UTC)
            usePos = pef2itrf76(usePos, epochuse)
            currentFrame = 1
        elseif currentFrame == 3 && dir
            epochuse = convert_jd(epoch, :TT)
            usePos = tod2mod76(usePos, epochuse)
            currentFrame = 4
        elseif currentFrame == 3
            epochuse = convert_jd(epoch, :UT1)
            usePos = tod2pef76(usePos, epochuse)
            currentFrame = 2
        elseif currentFrame == 4 && dir
            epochuse = convert_jd(epoch, :TT)
            usePos = mod2j200076(usePos, epochuse)
            currentFrame = 5
        elseif currentFrame == 4
            epochuse = convert_jd(epoch, :TT)
            usePos = mod2tod76(usePos, epochuse)
            currentFrame = 3
        else
            epochuse = convert_jd(epoch, :TT)
            usePos = j20002mod76(usePos, epochuse)
            currentFrame = 4
        end
        ktr += 1
        if ktr > 8
            error("Inf looped")
        end
    end

    if newFrame == :TEME
        epochuse = convert_jd(epoch, :TT)
        usePos = tod2teme(usePos, epochuse)
    end

    return usePos
end

"""
    (pos_new, vel_new) = convert_posvel(pos, vel, oldFrame, newFrame, epoch)

Convert an orbital position and velocity given in `oldFrame` to `newFrame` at a given `epoch`

Allowable frames are: `:ITRF`, `:PEF`, `:TOD`, `:TEME`, `:MOD`, `:J2000`

The input value for `epoch` is the Julian Date returned in two pieces, in the 
usual SOFA manner, which is designed to preserve time resolution. The full 
Julian Date is available as a single number by adding the two components of the
vector.

# Inputs
* `pos::AbstractVector`: 3-element position vector for the given velocity, in `oldFrame`
* `vel::AbstractVector`: 3-element velocity vector, in `oldFrame`
* `oldFrame::Symbol`: The frame for the input position and velocity
* `newFrame::Symbol`: The output frame to convert the velocity to
* `epoch::JulianDate`: The Julian Date for the specified position and velocity

"""
function convert_posvel(
        pos::AbstractVector{<:Real},
        vel::AbstractVector{<:Real},
        oldFrame::Symbol,
        newFrame::Symbol,
        epoch::JulianDate,
    )
    if length(pos) != 3
        error("Position vectors must be of length 3")
    end
    if length(vel) != 3
        error("Velocity vectors must be of length 3")
    end
    usePos = SVector{3}(pos)
    useVel = SVector{3}(vel)

    resPos, resVel = convert_posvel(usePos, useVel, oldFrame, newFrame, epoch)
    return (Vector(resPos), Vector(resVel))
end
function convert_posvel(
        pos::SVector{3, <:Real},
        vel::SVector{3, <:Real},
        oldFrame::Symbol,
        newFrame::Symbol,
        epoch::JulianDate,
    )
    if !(oldFrame in validFrames)
        error("Invalid source coordinate frame provided.")
    end
    oldFrameNum = _num_frame(oldFrame)
    if !(newFrame in validFrames)
        error("Invalid destination coordinate frame provided.")
    end
    newFrameNum = _num_frame(newFrame)
    T = promote_type(Float64, eltype(pos), eltype(vel), eltype(epoch))
    usePos = SVector{3, T}(pos)
    useVel = SVector{3, T}(vel)
    if newFrame == oldFrame
        return (usePos, useVel)
    end

    if oldFrame == :TEME
        epochuse = convert_jd(epoch, :TT)
        usePos = teme2tod(usePos, epochuse)
        useVel = teme2tod(useVel, epochuse)
    end

    currentFrame = oldFrameNum
    dir = newFrameNum > oldFrameNum
    ktr = 0
    while currentFrame != newFrameNum
        if currentFrame == 1
            epochuse = convert_jd(epoch, :UTC)
            usePos = itrf2pef76(usePos, epochuse)
            useVel = itrf2pef76(useVel, epochuse)
            currentFrame = 2
        elseif currentFrame == 2 && dir
            epochuse = convert_jd(epoch, :UT1)
            useVel = pef2tod76_vel(useVel, usePos, epochuse)
            usePos = pef2tod76(usePos, epochuse)
            currentFrame = 3
        elseif currentFrame == 2
            epochuse = convert_jd(epoch, :UTC)
            usePos = pef2itrf76(usePos, epochuse)
            useVel = pef2itrf76(useVel, epochuse)
            currentFrame = 1
        elseif currentFrame == 3 && dir
            epochuse = convert_jd(epoch, :TT)
            usePos = tod2mod76(usePos, epochuse)
            useVel = tod2mod76(useVel, epochuse)
            currentFrame = 4
        elseif currentFrame == 3
            epochuse = convert_jd(epoch, :UT1)
            usePos = tod2pef76(usePos, epochuse)
            useVel = tod2pef76_vel(useVel, usePos, epochuse)
            currentFrame = 2
        elseif currentFrame == 4 && dir
            epochuse = convert_jd(epoch, :TT)
            usePos = mod2j200076(usePos, epochuse)
            useVel = mod2j200076(useVel, epochuse)
            currentFrame = 5
        elseif currentFrame == 4
            epochuse = convert_jd(epoch, :TT)
            usePos = mod2tod76(usePos, epochuse)
            useVel = mod2tod76(useVel, epochuse)
            currentFrame = 3
        else
            epochuse = convert_jd(epoch, :TT)
            usePos = j20002mod76(usePos, epochuse)
            useVel = j20002mod76(useVel, epochuse)
            currentFrame = 4
        end
        ktr += 1
        if ktr > 8
            error("Inf looped")
        end
    end

    if newFrame == :TEME
        epochuse = convert_jd(epoch, :TT)
        usePos = tod2teme(usePos, epochuse)
        useVel = tod2teme(useVel, epochuse)
    end

    return (usePos, useVel)
end

"""
    state_new = convert_state(state, oldFrame, newFrame, epoch)

Convert an orbital state given in `oldFrame` to `newFrame` at a given `epoch`

Allowable frames are: `:ITRF`, `:PEF`, `:TOD`, `:TEME`, `:MOD`, `:J2000`

The input value for `epoch` is the Julian Date returned in two pieces, in the 
usual SOFA manner, which is designed to preserve time resolution. The full 
Julian Date is available as a single number by adding the two components of the
vector.

# Inputs
* `state::AbstractVector`: 6-element position/velocity vector, in `oldFrame`
* `oldFrame::Symbol`: The frame for the input position and velocity
* `newFrame::Symbol`: The output frame to convert the velocity to
* `epoch::JulianDate`: The Julian Date for the specified position and velocity

"""
function convert_state(
        state::AbstractVector{<:Real},
        oldFrame::Symbol,
        newFrame::Symbol,
        epoch::JulianDate,
    )
    if length(state) != 6
        error("State vectors must be of length 6")
    end

    usePos = SVector{3}(state[1], state[2], state[3])
    useVel = SVector{3}(state[4], state[5], state[6])

    newPos, newVel = convert_posvel(usePos, useVel, oldFrame, newFrame, epoch)
    return Vector(vcat(newPos, newVel))
end

function convert_state(
        state::SVector{6, <:Real},
        oldFrame::Symbol,
        newFrame::Symbol,
        epoch::JulianDate,
    )
    usePos = state[pos_inds]
    useVel = state[vel_inds]

    newPos, newVel = convert_posvel(usePos, useVel, oldFrame, newFrame, epoch)
    return vcat(newPos, newVel)
end

"""
    vel_new = convert_vel(pos, vel, oldFrame, newFrame, epoch)

Convert a velocity given in `oldFrame` to `newFrame` at a given `epoch`

Allowable frames are: `:ITRF`, `:PEF`, `:TOD`, `:TEME`, `:MOD`, `:J2000`

The input value for `epoch` is the Julian Date returned in two pieces, in the 
usual SOFA manner, which is designed to preserve time resolution. The full 
Julian Date is available as a single number by adding the two components of the
vector.

# Inputs
* `pos::AbstractVector`: 3-element position vector for the given velocity, in `oldFrame`
* `vel::AbstractVector`: 3-element velocity vector, in `oldFrame`
* `oldFrame::Symbol`: The frame for the input position and velocity
* `newFrame::Symbol`: The output frame to convert the velocity to
* `epoch::JulianDate`: The Julian Date for the specified position and velocity

"""
function convert_vel(
        pos::AbstractVector{<:Real},
        vel::AbstractVector{<:Real},
        oldFrame::Symbol,
        newFrame::Symbol,
        epoch::JulianDate,
    )
    _, newVel = convert_posvel(pos, vel, oldFrame, newFrame, epoch)
    return newVel
end
