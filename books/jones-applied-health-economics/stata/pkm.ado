*! pkm.ado -- after stset: Kaplan-Meier survivor function at given times, terms S_<t>
* pkm <id> <times>
program define pkm
    gettoken id times : 0
    tempvar S
    quietly sts generate `S' = s
    foreach t of local times {
        quietly summarize `S' if _t <= `t' & _st == 1
        local s = cond(r(N) == 0, 1, r(min))
        pnum `id' S_`t' `s'
    }
end
