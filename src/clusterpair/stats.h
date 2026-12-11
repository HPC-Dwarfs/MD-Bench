/*
 * Copyright (C)  NHR@FAU, University Erlangen-Nuremberg.
 * All rights reserved. This file is part of MD-Bench.
 * Use of this source code is governed by a LGPL-3.0
 * license that can be found in the LICENSE file.
 */
#include <atom.h>
#include <kernel_stats.h>
#include <neighbor.h>
#include <parameter.h>

#ifndef __STATS_H_
#define __STATS_H_

// rebuilt: the lists were built since the last call, so their overlap is sampled
void computeStats(
    Parameter* param, Atom* atom, Neighbor* neighbor, Stats* stats, int rebuilt);

#endif
