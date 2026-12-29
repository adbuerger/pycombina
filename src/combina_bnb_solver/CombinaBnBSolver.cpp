/*
 *
 * CombinaBnBSolver.cpp
 *
 * This file is part of pycombina.
 *
 * Copyright 2017-2018 Adrian Bürger, Clemens Zeile, Sebastian Sager, Moritz Diehl
 *
 * pycombina is free software: you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * pycombina is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 * GNU Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public License
 * along with pycombina. If not, see <http://www.gnu.org/licenses/>.
 *
 */

#include <algorithm>
#include <queue>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <stdexcept>

#include <pybind11/pybind11.h>

#include "CombinaBnBSolver.hpp"
#include "Monitor.hpp"
#include "Node.hpp"
#include "NodeQueue.hpp"

namespace py = pybind11;


template <class Map, class Key = typename Map::key_type, class Value = typename Map::mapped_type>
static Value get_with_default(const Map& map, const Key& key, const Value& def) {
    auto it = map.find(key);
    if(it != map.end()) {
        return (Value)it->second;
    }
    else {
        return def;
    }
}


static void rethrow_unless_keyboard_interrupt(py::error_already_set const & error) {

    if (!error.matches(PyExc_KeyboardInterrupt)) {

        throw error;
    }
}


CombinaBnBSolver::CombinaBnBSolver(std::vector<double> const & dt, 
                       std::vector<std::vector<double>> const & b_rel,
                       
                       unsigned int const & n_c,
                       unsigned int const & n_t,

                       std::vector<unsigned int> const & n_max_switches,
                       std::vector<double> const & min_up_time,
                       std::vector<double> const & min_down_time,
                       std::vector<double> const & max_up_time,
                       std::vector<double> const & total_max_up_time,

                       std::vector<std::vector<unsigned int>> const & b_valid,
                       std::vector<std::vector<unsigned int>> const & b_adjacencies,

                       unsigned int const & b_active_pre)

    : dt(dt),
      b_rel(b_rel),

      n_c(n_c),
      n_t(n_t),

      n_max_switches(n_max_switches),
      min_up_time(min_up_time),
      min_down_time(min_down_time),
      max_up_time(max_up_time),
      total_max_up_time(total_max_up_time),

      b_valid(b_valid),
      b_adjacencies(b_adjacencies),

      b_active_pre(b_active_pre),

      sum_eta(2, std::vector<std::vector<double>> (b_rel.size(), 
        std::vector<double> (b_rel[0].size() + 1, 0.0))),
      t_remaining(dt.size() + 1, 0.0),
      valid_until_end_from(b_rel.size(), 0),

      node_queue(nullptr),
      best_node(nullptr),
      ub_bnb(std::numeric_limits<double>::infinity()),

      b_bin(b_rel.size(), std::vector<unsigned int>(b_rel[0].size(), 0)),
  
      n_iter(0),
      n_print(0),

      n_sol(0),

      max_iter(5000000),
      max_cpu_time(3e2),
      verbosity(2),
      solution_time(0.0),

      user_interrupt(false),
      t_signal_check(clock()),

      status(1),
      monitor_(),
      nodeseq(0)

{

    prepare_bnb();

}


CombinaBnBSolver::~CombinaBnBSolver(){

}


void CombinaBnBSolver::prepare_bnb() {

    precompute_sum_of_etas();
    precompute_last_switch_data();

}


void CombinaBnBSolver::precompute_sum_of_etas() {

    // sum_eta[.][i][j] accumulates the intervals j, ..., n_t-1. The additional
    // entry at n_t remains 0, as no intervals are left at the end of the horizon.

    for(unsigned int i = 0; i < n_c; i++) {

        for(int j = n_t-1; j >= 0; j--) {

            sum_eta[0][i][j] = sum_eta[0][i][j+1] + dt[j] * b_rel[i][j];
            sum_eta[1][i][j] = sum_eta[1][i][j+1] + dt[j] * (b_rel[i][j] - 1.0);
        }
    }
}


void CombinaBnBSolver::precompute_last_switch_data() {

    for(int j = n_t-1; j >= 0; j--) {

        t_remaining[j] = t_remaining[j+1] + dt[j];
    }

    for(unsigned int i = 0; i < n_c; i++) {

        for(unsigned int j = 0; j < n_t; j++) {

            if (b_valid[i][j] != 1) {

                valid_until_end_from[i] = j + 1;
            }
        }
    }
}


void CombinaBnBSolver::run(bool use_warm_start) {

    if(!node_queue) {
        node_queue = NodeQueue::create(this);
    }

    if(monitor_) {
        monitor_->on_start_search();
    }

    add_nodes_to_queue(nullptr);
    run_bnb();

    if(monitor_) {
        monitor_->on_stop_search();
    }

    retrieve_solution();
}

bool CombinaBnBSolver::control_activation_forbidden(
    unsigned int const b_active_child, unsigned int const b_active_parent,
    std::vector<unsigned int> const & sigma_child,
    std::vector<double> const & min_down_time_parent,
    std::vector<double> const & up_time_parent,
    std::vector<double> const & total_up_time_parent,
    unsigned int const depth_child) {

    double min_up_time_fulfilled(0.0);
    std::vector<double> up_time_child_test(up_time_parent);
    std::vector<double> total_up_time_child_test(total_up_time_parent);
    unsigned int depth_child_test(depth_child);

    // staying active and the first activation without a previously active control are no switches
    bool const is_switch = (b_active_child != b_active_parent) && (b_active_parent < n_c);

    if (is_switch && ((sigma_child[b_active_child] >= n_max_switches[b_active_child]) ||
        (sigma_child[b_active_parent] >= n_max_switches[b_active_parent]))) {

        return true;
    }

    if (min_down_time_parent[b_active_child] > 0.0) {

        return true;
    }
        
    if ((b_active_parent < n_c) && (b_adjacencies[b_active_child][b_active_parent] == 0)) {

        return true;
    }

    // the minimum up time only applies when a control is activated
    if (b_active_child == b_active_parent) {
        min_up_time_fulfilled = min_up_time[b_active_child];
    }
    else {

        // the maximum up time starts again with each activation
        up_time_child_test[b_active_child] = 0.0;
    }

    // a control that uses its last switch stays active until the end of the horizon
    bool const is_last_switch = is_switch &&
        (sigma_child[b_active_child] + 1 == n_max_switches[b_active_child]);

    // use precomputed values, as a loop until the end is slow for long horizons
    if (is_last_switch) {

        return (depth_child < valid_until_end_from[b_active_child]) ||
            ((depth_child + 1 < n_t) && (b_adjacencies[b_active_child][b_active_child] == 0)) ||
            (t_remaining[depth_child] > max_up_time[b_active_child]) ||
            (total_up_time_parent[b_active_child] + t_remaining[depth_child] > total_max_up_time[b_active_child]);
    }

    do {

        if (b_valid[b_active_child][depth_child_test] != 1) {

            return true;
        }

        // from the second interval on, the control must be allowed to stay active
        if ((depth_child_test > depth_child) && (b_adjacencies[b_active_child][b_active_child] == 0)) {

            return true;
        }
        
        min_up_time_fulfilled += dt[depth_child_test];
        up_time_child_test[b_active_child] += dt[depth_child_test];
        total_up_time_child_test[b_active_child] += dt[depth_child_test];
        depth_child_test++;

    } while((min_up_time[b_active_child] > min_up_time_fulfilled) && (depth_child_test < n_t));

    return (up_time_child_test[b_active_child] > max_up_time[b_active_child] ||
        total_up_time_child_test[b_active_child] > total_max_up_time[b_active_child]);
}


void CombinaBnBSolver::compute_child_node_properties(
    unsigned int const b_active_child, unsigned int const b_active_parent,
    std::vector<double> & eta_child, std::vector<unsigned int> & sigma_child,
    std::vector<double> & min_down_time_child, std::vector<double> & up_time_child,
    std::vector<double> & total_up_time_child,
    double const lb_parent, double* lb_child, unsigned int* depth_child) {

    double min_up_time_fulfilled(0.0);

    // with its last switch, eta of a control is computed until the end of the horizon,
    // which never happens for controls that are not allowed to switch at all
    auto const eta_is_final = [&](unsigned int const i) {
        return (n_max_switches[i] > 0) && (sigma_child[i] >= n_max_switches[i]);
    };

    if (b_active_child == b_active_parent) {
        min_up_time_fulfilled = min_up_time[b_active_child];
    }
    else {

        up_time_child[b_active_child] = 0.0;

        if (b_active_parent < n_c) {

            // parent control is deactivated: start its minimum down time, reduced in the loop below
            min_down_time_child[b_active_parent] = min_down_time[b_active_parent];
        }
    }

    do {

        for(unsigned int i = 0; i < n_c; i++){

            if(!eta_is_final(i)) {
            
                eta_child[i] += dt[*depth_child] * 
                    (b_rel[i][*depth_child] - double(b_active_child == i));
                
            }

            min_down_time_child[i] = fmax(0, min_down_time_child[i] - dt[*depth_child]);
        }

        min_up_time_fulfilled += dt[*depth_child];
        up_time_child[b_active_child] += dt[*depth_child];
        total_up_time_child[b_active_child] += dt[*depth_child];
        
        (*depth_child)++;


    } while((min_up_time[b_active_child] > min_up_time_fulfilled) && (*depth_child < n_t));


    if ((b_active_child != b_active_parent) && (b_active_parent < n_c)) {

        sigma_child[b_active_parent]++;
        sigma_child[b_active_child]++;

        if (sigma_child[b_active_parent] == n_max_switches[b_active_parent]) {

            eta_child[b_active_parent] += sum_eta[0][b_active_parent][*depth_child];
        }

        if (sigma_child[b_active_child] == n_max_switches[b_active_child]) {

            eta_child[b_active_child] += sum_eta[1][b_active_child][*depth_child];

            for (unsigned int i = 0; i < n_c; i++) {

                if (!eta_is_final(i)) {

                    eta_child[i] += sum_eta[0][i][*depth_child];
                }
            }

            *depth_child = n_t;
        }
    }


    for(unsigned int j = 0; j < n_c; j++){

        *lb_child = fmax(*lb_child, fabs(eta_child[j]));
    }

    *lb_child = fmax(lb_parent, fabs(*lb_child));
}


NodePtr CombinaBnBSolver::create_or_fathom_child_node(const NodePtr& parent_node, 
    unsigned int const b_active_child, std::vector<unsigned int> const & sigma_child,
    std::vector<double> const & min_down_time_child,
    std::vector<double> const & up_time_child,
    std::vector<double> const & total_up_time_child, double const depth_child,
    std::vector<double> const & eta_child, double const lb_child) {

    NodePtr child_node(nullptr);

    for (unsigned int i = 0; i < n_c; i++) {

        if(sigma_child[i] > n_max_switches[i]) {

            throw std::runtime_error( 
                std::string("Node switches exceeds n_max-switches, this should not happen.") 
                + std::string("\n Please contact the developers."));
        }
    }

    if(lb_child < ub_bnb) {
        return std::make_shared<Node>(parent_node, nodeseq++,
            b_active_child, sigma_child, min_down_time_child,
            up_time_child, total_up_time_child, depth_child,
            eta_child, lb_child);
    }
    else {
        return nullptr;
    }
}


void CombinaBnBSolver::run_bnb() {

    std::clock_t t_start;
    std::clock_t t_update;
    std::clock_t t_current;
    std::clock_t t_end;
    
    if (verbosity > 0) {
        print("Running Branch and Bound ... \n");
    }

    t_start = clock();

    NodePtr active_node;

    while(!node_queue->empty() && !termination_criterion_reached(n_iter, t_start)) {

        ++n_iter;

        active_node = node_queue->top();
        node_queue->pop();

        if(monitor_) {
            monitor_->on_select(active_node);
        }

        if(active_node->get_lb() < ub_bnb) {

            if(active_node->get_depth() == n_t) {

                t_update = clock();
                set_new_best_node(active_node);
                display_solution_update(true, double(t_update - t_start) / CLOCKS_PER_SEC);

                if(monitor_) {
                    monitor_->on_change(active_node, NODE_INTEGER);
                }
            }
            else {

                add_nodes_to_queue(active_node);
            }
        }
        else {

            if(monitor_) {
                monitor_->on_change(active_node, NODE_FATHOMED);
            }
        }

        if (n_iter % (int)1e6 == 0) {

            t_current = clock();
            display_solution_update(false, double(t_current - t_start) / CLOCKS_PER_SEC);
        }
    }

    node_queue->clear();

    // Ctrl-C since the last check would otherwise raise an error after returning
    check_for_user_interrupt();

    t_end = clock();
    solution_time = double(t_end- t_start) / CLOCKS_PER_SEC;

    std::string s_n_iter = std::to_string(n_iter);
    s_n_iter.insert(0, 12 - s_n_iter.length(), ' ');

    std::ostringstream streamObj;

    if (user_interrupt) {

        streamObj << "\n    User interrupt";
        status = 5;

    } else if (n_iter >= max_iter) {

        streamObj << "\n    Maximum number of iterations exceeded";
        status = 3;

    } else if (solution_time >= max_cpu_time) {

        streamObj << "\n    Maximum CPU time exceeded";
        status = 4;

    } else if (n_sol == 0) {

        streamObj << "\n    Problem is infeasible";
        status = 6;

    } else {

        streamObj << "\n    Optimal solution found";
        status = 2;
    }

    streamObj << std::scientific << "\n\n    Best solution:    ";

    if (n_sol > 0) {
        streamObj << ub_bnb;
    } else {
        streamObj << "none";
    }

    streamObj << "\n    Total iterations: " << s_n_iter 
        << "\n    Total runtime:    " << solution_time
        << " s";

    if (verbosity > 0) {
        print(streamObj.str() + "\n\n");
    }
}


bool CombinaBnBSolver::termination_criterion_reached(int n_iter, std::clock_t t_start) {

    std::clock_t t_current = clock();

    // look for Ctrl-C about ten times per second, as this requires the GIL
    if (double(t_current - t_signal_check) / CLOCKS_PER_SEC >= 0.1) {

        t_signal_check = t_current;
        check_for_user_interrupt();
    }

    return ((n_iter >= max_iter) || 
        ((double(t_current - t_start) / CLOCKS_PER_SEC) >= max_cpu_time) ||
        user_interrupt);
}


void CombinaBnBSolver::check_for_user_interrupt() {

    py::gil_scoped_acquire lock;

    if (PyErr_CheckSignals() != 0) {

        rethrow_unless_keyboard_interrupt(py::error_already_set());
        user_interrupt = true;
    }
}


void CombinaBnBSolver::print(std::string const & message) {

    py::gil_scoped_acquire lock;

    // Python also looks for Ctrl-C while printing
    try {
        py::print(message);
    }
    catch (py::error_already_set const & error) {
        rethrow_unless_keyboard_interrupt(error);
        user_interrupt = true;
    }
}


void CombinaBnBSolver::set_new_best_node(const NodePtr& active_node) {
    best_node = active_node;
    ub_bnb = best_node->get_lb();
    ++n_sol;
}


void CombinaBnBSolver::display_solution_update(bool solution_update, double runtime) {
    if ((verbosity > 1) && (n_print++ % 10 == 0)) {

        print("    Iteration   Upper bound    Branches     Runtime (s)    ");
    }

    std::string s_n_iter = std::to_string(n_iter);
    s_n_iter.insert(0, 10 - s_n_iter.length(), ' ');

    std::string s_node_queue_size = std::to_string(node_queue->size());
    s_node_queue_size.insert(0, 10 - s_node_queue_size.length(), ' ');

    std::ostringstream streamObj;

    streamObj << std::scientific;

    if (solution_update) {
        
        streamObj << " U ";

    } else {

        streamObj << "   ";
    }

    streamObj << s_n_iter
        << "   " << ub_bnb << "   "
        << s_node_queue_size << "   " << runtime;
    
    if (verbosity > 1) {
     
        print(streamObj.str());
    }

}


void CombinaBnBSolver::add_nodes_to_queue(const NodePtr& parent_node) {
    std::vector<NodePtr> children;
    unsigned int b_active_parent;
    double lb_parent;
    bool node_feasible = false;

    if(parent_node) {
        b_active_parent = parent_node->get_b_active();
        lb_parent = parent_node->get_lb();
    }
    else {
        b_active_parent = b_active_pre;
        lb_parent = 0.0;
    }

    for(unsigned int b_active_child = 0; b_active_child < n_c; b_active_child++){

        std::vector<double> eta_child;
        std::vector<unsigned int> sigma_child;
        std::vector<double> min_down_time_child;
        std::vector<double> up_time_child;
        std::vector<double> total_up_time_child;
        unsigned int depth_child;
        double lb_child = lb_parent;

        if(parent_node) {
            eta_child = parent_node->get_eta();
            sigma_child = parent_node->get_sigma();
            min_down_time_child = parent_node->get_min_down_time();
            up_time_child = parent_node->get_up_time();
            total_up_time_child = parent_node->get_total_up_time();
            depth_child = parent_node->get_depth();
        }
        else {
            eta_child = std::vector<double>(n_c, 0.0);
            sigma_child = std::vector<unsigned int>(n_c, 0);
            min_down_time_child = std::vector<double>(n_c, 0.0);
            up_time_child = std::vector<double>(n_c, 0.0);
            total_up_time_child = std::vector<double>(n_c, 0.0);
            depth_child = 0;
        }

        if (!control_activation_forbidden(b_active_child,
            b_active_parent, sigma_child, min_down_time_child,
            up_time_child, total_up_time_child, depth_child)) {

            node_feasible = true;

            compute_child_node_properties(b_active_child, b_active_parent,
                eta_child, sigma_child, min_down_time_child, up_time_child,
                total_up_time_child, lb_parent, &lb_child, &depth_child);

            NodePtr child = create_or_fathom_child_node(parent_node, b_active_child, sigma_child,
                min_down_time_child, up_time_child, total_up_time_child,
                depth_child, eta_child, lb_child);

            if(child) {

                if(monitor_) {

                    monitor_->on_create(child);
                }

                children.emplace_back(std::move(child));
            }
	    }
    }

    node_queue->push(children);

    if(parent_node && monitor_) {
        if(!node_feasible) {
            monitor_->on_change(parent_node, NODE_INFEASIBLE);
        }
        else if(children.empty()) {
            monitor_->on_change(parent_node, NODE_FATHOMED);
        }
        else {
            monitor_->on_change(parent_node, NODE_SOLVED);
        }
    }
}


void CombinaBnBSolver::retrieve_solution() {
    size_t node_range_begin;

    NodePtr active_node = best_node;

    while(active_node) {
        NodePtr parent_node = active_node->get_parent();
        node_range_begin = parent_node ? parent_node->get_depth() : 0;

        const size_t b_active = active_node->get_b_active();
        size_t idx = active_node->get_depth() - 1;
        do {
            b_bin[b_active][idx] = 1;
        } while(idx-- > node_range_begin);

        active_node = std::move(parent_node);
    }
   
    best_node.reset();
}


double CombinaBnBSolver::get_eta() const {

    return ub_bnb;
}


const std::vector<double>& CombinaBnBSolver::get_dt() const {
    return dt;
}


std::vector<std::vector<unsigned int>> CombinaBnBSolver::get_b_bin() const {

    return b_bin;
}


unsigned int CombinaBnBSolver::get_status() const {

    return status;
}


unsigned long CombinaBnBSolver::get_num_sol() const {
    return n_sol;
}


unsigned int CombinaBnBSolver::get_num_time() const {
    return n_t;
}


unsigned int CombinaBnBSolver::get_num_ctrl() const {
    return n_c;
}


const std::vector<unsigned int>& CombinaBnBSolver::get_num_max_switches() const {
    return n_max_switches;
}
