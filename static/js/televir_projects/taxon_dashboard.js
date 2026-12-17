/* Taxon appearance dashboard modal */
(function ($) {
    "use strict";

    const state = {
        searchTimer: null,
        searchXhr: null,
        dashboardXhr: null,
        tagsXhr: null,
        chart: null,
        dashboard: null,
        activeProjectId: null,
        selectedTaxid: null,
        projectTagId: null,
        searchMode: "report_description"
    };

    const SEARCH_MODES = {
        report_description: {
            label: "Search report description",
            placeholder: "Type an organism, gene or report description...",
            empty: "No matching report descriptions."
        },
        taxon_name: {
            label: "Search taxon name",
            placeholder: "Type a taxon name (e.g. Influenza A virus)...",
            empty: "No matching taxa."
        }
    };

    function updateSearchModeUi() {
        const mode = SEARCH_MODES[state.searchMode] || SEARCH_MODES.report_description;
        $("#id_taxon_dashboard_search_label").text(mode.label);
        $("#id_taxon_dashboard_search").attr("placeholder", mode.placeholder);
    }

    function escapeHtml(value) {
        return String(value === null || value === undefined ? "" : value)
            .replace(/&/g, "&amp;")
            .replace(/</g, "&lt;")
            .replace(/>/g, "&gt;")
            .replace(/"/g, "&quot;")
            .replace(/'/g, "&#039;");
    }

    function formatMetric(value, digits) {
        if (value === null || value === undefined || value === "") {
            return "N/A";
        }
        const numeric = Number(value);
        if (Number.isNaN(numeric)) {
            return String(value);
        }
        if (digits === undefined) {
            digits = 3;
        }
        return numeric.toFixed(digits);
    }

    function formatInteger(value) {
        return formatMetric(value, 0);
    }

    function formatDate(value) {
        if (!value) {
            return "Unknown date";
        }
        const parsed = new Date(value);
        if (Number.isNaN(parsed.getTime())) {
            return String(value);
        }
        const day = String(parsed.getDate()).padStart(2, "0");
        const month = String(parsed.getMonth() + 1).padStart(2, "0");
        const year = parsed.getFullYear();
        return day + "/" + month + "/" + year;
    }

    function windowsText(report) {
        if (!report) {
            return "N/A";
        }
        const raw = report.windows_covered;
        const percent = report.windows_covered_percent;
        if (!raw && (percent === null || percent === undefined)) {
            return "N/A";
        }
        let text = raw ? String(raw) : "";
        if (percent !== null && percent !== undefined) {
            text += (text ? " " : "") + "(" + formatMetric(percent, 1) + "%)";
        }
        return text;
    }

    function controlText(report, isControlSample) {
        const parts = [];
        if (isControlSample) {
            parts.push("Control sample");
        }
        if (report && report.control_flag_str) {
            parts.push(report.control_flag_str);
        }
        return parts.join("; ");
    }

    function root() {
        return $("#id_taxon_dashboard_root");
    }

    function clearError() {
        $("#id_taxon_dashboard_error").hide().text("");
    }

    function showError(message) {
        $("#id_taxon_dashboard_error").text(message || "Request failed.").show();
    }

    function destroyTimelineChart() {
        if (state.chart) {
            state.chart.destroy();
            state.chart = null;
        }
    }

    function clearDashboardResults() {
        state.dashboard = null;
        state.activeProjectId = null;
        destroyTimelineChart();
        $("#id_taxon_dashboard_selected").hide().empty();
        $("#id_taxon_dashboard_summary").hide().empty();
        $("#id_taxon_dashboard_timeline_section").hide();
        $("#id_taxon_dashboard_timeline_table tbody").empty();
        $("#id_taxon_dashboard_projects_section").hide();
        $("#id_taxon_dashboard_projects_table tbody").empty();
        $("#id_taxon_dashboard_samples_section").hide();
        $("#id_taxon_dashboard_samples_table tbody").empty();
        $("#id_taxon_dashboard_project_reset").hide();
    }

    function renderTaxon(taxon) {
        taxon = taxon || {};
        const name = taxon.name || taxon.taxid || "";
        const meta = [];
        if (taxon.taxid) {
            meta.push("taxid " + taxon.taxid);
        }
        if (taxon.rank) {
            meta.push(taxon.rank);
        }
        let html = '<div class="alert alert-info mb-0"><h5 class="mb-1">' +
            escapeHtml(name) +
            ' <small class="text-muted">' + escapeHtml(meta.join(" • ")) + "</small></h5>";
        if (taxon.lineage) {
            html += '<div class="small text-muted">' + escapeHtml(taxon.lineage) + "</div>";
        }
        html += "</div>";
        $("#id_taxon_dashboard_selected").html(html).show();
    }

    function renderSummary(summary) {
        summary = summary || {};
        const cards = [
            ["Projects", summary.projects_count],
            ["Samples", summary.samples_count],
            ["Reports", summary.reports_count],
            ["Workflows", summary.workflow_count],
            ["Mapped reads", summary.mapped_reads_total],
            ["Max coverage", formatMetric(summary.coverage_max)],
            ["Mean coverage", formatMetric(summary.coverage_mean)],
            ["Max ref. prop.", formatMetric(summary.ref_proportion_max)],
            ["Max mapped prop.", formatMetric(summary.mapped_proportion_max)],
            ["Max windows", summary.windows_covered_percent_max !== null && summary.windows_covered_percent_max !== undefined ? formatMetric(summary.windows_covered_percent_max, 1) + "%" : "N/A"],
            ["Control hits", summary.control_flagged_reports],
            ["Control samples", summary.control_samples]
        ];
        let html = "";
        cards.forEach(function (card) {
            const label = card[0];
            const value = card[1];
            html += '<div class="col-6 col-md-4 col-xl-2 mb-2">' +
                '<div class="card h-100"><div class="card-body p-2">' +
                '<div class="small text-muted">' + escapeHtml(label) + "</div>" +
                '<div class="font-weight-bold">' + escapeHtml(value === null || value === undefined ? "N/A" : value) + "</div>" +
                "</div></div></div>";
        });
        $("#id_taxon_dashboard_summary").html(html).show();
    }

    function renderProjects(projects) {
        const $tbody = $("#id_taxon_dashboard_projects_table tbody");
        $tbody.empty();

        if (!projects || projects.length === 0) {
            $tbody.append('<tr><td colspan="9" class="text-muted">No projects contain this taxon.</td></tr>');
        } else {
            projects.forEach(function (project) {
                const selectedClass = state.activeProjectId === project.project_id ? " table-info" : "";
                $tbody.append(
                    '<tr class="taxon-dashboard-project-row' + selectedClass + '" data-project-id="' + escapeHtml(project.project_id) + '" style="cursor: pointer;">' +
                    '<td><a href="' + escapeHtml(project.project_url) + '">' + escapeHtml(project.project_name || "") + "</a></td>" +
                    "<td>" + escapeHtml(project.samples_with_taxon) + " / " + escapeHtml(project.samples_total) + "</td>" +
                    "<td>" + escapeHtml(project.reports_count) + "</td>" +
                    "<td>" + escapeHtml(project.workflow_count) + "</td>" +
                    "<td>" + escapeHtml(formatInteger(project.mapped_reads_total)) + "</td>" +
                    "<td>" + escapeHtml(formatMetric(project.coverage_max)) + "</td>" +
                    "<td>" + escapeHtml(formatMetric(project.coverage_mean)) + "</td>" +
                    "<td>" + escapeHtml(formatMetric(project.ref_proportion_max)) + "</td>" +
                    "<td>" + escapeHtml(project.control_flagged_reports) + "</td>" +
                    "</tr>"
                );
            });
        }
        $("#id_taxon_dashboard_projects_section").show();
    }

    function renderSamples(samples) {
        samples = samples || [];
        let visibleSamples = samples;
        if (state.activeProjectId !== null) {
            visibleSamples = samples.filter(function (sample) {
                return sample.project_id === state.activeProjectId;
            });
        }

        const $tbody = $("#id_taxon_dashboard_samples_table tbody");
        $tbody.empty();

        if (visibleSamples.length === 0) {
            $tbody.append('<tr><td colspan="11" class="text-muted">No samples contain this taxon.</td></tr>');
        } else {
            visibleSamples.forEach(function (sample) {
                const best = sample.best_report || {};
                const workflowLink = best.run_url
                    ? '<a href="' + escapeHtml(best.run_url) + '">' + escapeHtml(best.run_name || best.run_id) + "</a>"
                    : "N/A";
                const sampleLinks = '<a href="' + escapeHtml(sample.sample_url) + '">' + escapeHtml(sample.sample_name || "") + "</a>" +
                    ' <a href="' + escapeHtml(sample.compound_report_url) + '" class="small">(combined)</a>';
                $tbody.append(
                    "<tr>" +
                    '<td><a href="' + escapeHtml(sample.project_url) + '">' + escapeHtml(sample.project_name || "") + "</a></td>" +
                    "<td>" + sampleLinks + "</td>" +
                    "<td>" + escapeHtml(sample.reports_count) + "</td>" +
                    "<td>" + escapeHtml(sample.workflow_count) + "</td>" +
                    "<td>" + workflowLink + "</td>" +
                    "<td>" + escapeHtml(formatMetric(best.coverage)) + "</td>" +
                    "<td>" + escapeHtml(formatInteger(best.mapped_reads)) + "</td>" +
                    "<td>" + escapeHtml(formatMetric(best.ref_proportion)) + "</td>" +
                    "<td>" + escapeHtml(formatMetric(best.mapped_proportion)) + "</td>" +
                    "<td>" + escapeHtml(windowsText(best)) + "</td>" +
                    "<td>" + escapeHtml(controlText(best, sample.sample_is_control)) + "</td>" +
                    "</tr>"
                );
            });
        }

        $("#id_taxon_dashboard_project_reset").toggle(state.activeProjectId !== null);
        $("#id_taxon_dashboard_samples_section").show();
    }

    function renderTimelineChart(events) {
        destroyTimelineChart();
        const $chartCanvas = $("#id_taxon_dashboard_timeline_chart");
        const $chartWrap = $("#id_taxon_dashboard_timeline_chart_wrap");
        const $chartEmpty = $("#id_taxon_dashboard_timeline_chart_empty");

        if (!events || events.length === 0 || typeof Chart === "undefined") {
            $chartWrap.hide();
            $chartEmpty.show();
            return;
        }

        $chartWrap.show();
        $chartEmpty.hide();

        const labels = events.map(function (event) { return formatDate(event.last_modified); });
        const hitCounts = events.map(function (event) { return event.hits; });
        const refProportions = events.map(function (event) {
            return event.ref_proportion_max === null || event.ref_proportion_max === undefined ? null : event.ref_proportion_max;
        });

        const context = $chartCanvas[0].getContext("2d");
        state.chart = new Chart(context, {
            type: "bar",
            data: {
                labels: labels,
                datasets: [
                    {
                        label: "Hit count",
                        type: "bar",
                        yAxisID: "y-hits",
                        data: hitCounts,
                        backgroundColor: "rgba(47, 107, 237, 0.35)",
                        borderColor: "rgba(47, 107, 237, 0.85)",
                        borderWidth: 1
                    },
                    {
                        label: "Ref. proportion (max)",
                        type: "line",
                        yAxisID: "y-ref",
                        data: refProportions,
                        borderColor: "rgba(220, 53, 69, 0.95)",
                        backgroundColor: "rgba(220, 53, 69, 0.1)",
                        borderWidth: 2,
                        fill: false,
                        spanGaps: true
                    }
                ]
            },
            options: {
                responsive: true,
                maintainAspectRatio: false,
                tooltips: {
                    mode: "index",
                    intersect: false,
                    callbacks: {
                        afterBody: function (tooltipItems) {
                            if (!tooltipItems || !tooltipItems.length) {
                                return "";
                            }
                            const event = events[tooltipItems[0].index];
                            return [
                                "Samples: " + event.samples,
                                "Projects: " + event.projects,
                                "Mapped reads: " + event.mapped_reads,
                                "Max coverage: " + formatMetric(event.max_coverage)
                            ];
                        }
                    }
                },
                scales: {
                    xAxes: [{
                        scaleLabel: { display: true, labelString: "Run last modified" },
                        ticks: { autoSkip: true, maxTicksLimit: 10 }
                    }],
                    yAxes: [
                        {
                            id: "y-hits",
                            position: "left",
                            beginAtZero: true,
                            ticks: { precision: 0 },
                            scaleLabel: { display: true, labelString: "Hit count" }
                        },
                        {
                            id: "y-ref",
                            position: "right",
                            beginAtZero: true,
                            gridLines: { drawOnChartArea: false },
                            scaleLabel: { display: true, labelString: "Ref. proportion" }
                        }
                    ]
                }
            }
        });
    }

    function renderTimeline(timeline) {
        timeline = timeline || {};
        const events = timeline.events || [];
        const hits = timeline.hits || [];

        renderTimelineChart(events);

        const $tbody = $("#id_taxon_dashboard_timeline_table tbody");
        $tbody.empty();
        if (hits.length === 0) {
            $tbody.append('<tr><td colspan="12" class="text-muted">No historical hits found.</td></tr>');
        } else {
            hits.forEach(function (hit) {
                const projectCell = hit.project_url
                    ? '<a href="' + escapeHtml(hit.project_url) + '">' + escapeHtml(hit.project_name || "") + "</a>"
                    : escapeHtml(hit.project_name || "");
                const sampleLink = hit.sample_url
                    ? '<a href="' + escapeHtml(hit.sample_url) + '">' + escapeHtml(hit.sample_name || "") + "</a>"
                    : escapeHtml(hit.sample_name || "");
                const workflowLink = hit.run_url
                    ? '<a href="' + escapeHtml(hit.run_url) + '">' + escapeHtml(hit.run_name || hit.run_id) + "</a>"
                    : "N/A";
                $tbody.append(
                    "<tr>" +
                    "<td>" + escapeHtml(formatDate(hit.last_modified)) + "</td>" +
                    "<td>" + projectCell + "</td>" +
                    "<td>" + sampleLink + "</td>" +
                    "<td>" + workflowLink + "</td>" +
                    "<td>" + escapeHtml(hit.taxid || "") + (hit.accid ? "<br><span class=\"small text-muted\">" + escapeHtml(hit.accid) + "</span>" : "") + "</td>" +
                    "<td>" + escapeHtml(hit.description || "") + "</td>" +
                    "<td>" + escapeHtml(formatMetric(hit.coverage)) + "</td>" +
                    "<td>" + escapeHtml(formatInteger(hit.mapped_reads)) + "</td>" +
                    "<td>" + escapeHtml(formatMetric(hit.ref_proportion)) + "</td>" +
                    "<td>" + escapeHtml(formatMetric(hit.mapped_proportion)) + "</td>" +
                    "<td>" + escapeHtml(windowsText(hit)) + "</td>" +
                    "<td>" + escapeHtml(controlText(hit, hit.sample_is_control)) + "</td>" +
                    "</tr>"
                );
            });
        }
        $("#id_taxon_dashboard_timeline_section").show();
    }

    function tagFilterData(data) {
        if (state.projectTagId !== null && state.projectTagId !== undefined) {
            data.tag_id = state.projectTagId;
        }
        return data;
    }

    function loadProjectTags() {
        if (state.tagsXhr) {
            state.tagsXhr.abort();
            state.tagsXhr = null;
        }
        const xhr = $.ajax({
            url: root().attr("tags-url"),
            method: "GET",
            dataType: "json",
            headers: { "X-Requested-With": "XMLHttpRequest" }
        });
        state.tagsXhr = xhr;

        xhr.done(function (data) {
            if (!data || !data.is_ok) {
                return;
            }
            const $select = $("#id_taxon_dashboard_tag_filter");
            const previousTagId = state.projectTagId;
            $select.empty().append($('<option value=""></option>').text("All projects"));
            (data.tags || []).forEach(function (tag) {
                $select.append(
                    $('<option></option>').attr("value", String(tag.id)).text(tag.name)
                );
            });
            if (previousTagId !== null) {
                const previousValue = String(previousTagId);
                if ($select.find('option[value="' + previousValue.replace(/"/g, "") + '"]').length) {
                    $select.val(previousValue);
                } else {
                    state.projectTagId = null;
                    $select.val("");
                    if (state.selectedTaxid) {
                        loadDashboard(state.selectedTaxid);
                    } else {
                        clearDashboardResults();
                    }
                }
            }
        }).always(function () {
            if (state.tagsXhr === xhr) {
                state.tagsXhr = null;
            }
        });
    }

    function renderCandidates(matches) {
        const $container = $("#id_taxon_dashboard_candidates").empty();
        const modeConfig = SEARCH_MODES[state.searchMode] || SEARCH_MODES.report_description;
        if (!matches || matches.length === 0) {
            $container.append('<div class="text-muted small">' + escapeHtml(modeConfig.empty) + "</div>");
            return;
        }
        matches.forEach(function (match) {
            const meta = [];
            let title;
            if (state.searchMode === "taxon_name") {
                title = match.taxon_name || match.description || "(no taxon name)";
                if (match.rank) {
                    meta.push(match.rank);
                }
                if (match.taxid) {
                    meta.push("taxid " + match.taxid);
                }
                if (match.lineage) {
                    meta.push(match.lineage);
                }
            } else {
                title = match.description || "(no description)";
                if (match.taxon_name) {
                    meta.push(match.taxon_name + (match.rank ? " (" + match.rank + ")" : ""));
                }
                if (match.taxid) {
                    meta.push("taxid " + match.taxid);
                }
                if (match.accid) {
                    meta.push(match.accid);
                }
            }
            const $button = $('<button type="button" class="list-group-item list-group-item-action taxon-dashboard-candidate"></button>')
                .attr("data-taxid", match.taxid)
                .html(
                    "<div><strong>" + escapeHtml(title) + "</strong></div>" +
                    '<div class="small text-muted">' + escapeHtml(meta.join(" • ")) + "</div>"
                );
            $container.append($button);
        });
    }

    function loadDashboard(taxid) {
        if (state.dashboardXhr) {
            state.dashboardXhr.abort();
            state.dashboardXhr = null;
        }
        clearError();
        clearDashboardResults();
        $("#id_taxon_dashboard_selected").html('<div class="alert alert-secondary mb-0">Loading dashboard…</div>').show();
        $("#id_taxon_dashboard_dashboard_spinner").show();

        const xhr = $.ajax({
            url: root().attr("dashboard-url"),
            method: "GET",
            data: tagFilterData({ taxid: taxid }),
            dataType: "json",
            headers: { "X-Requested-With": "XMLHttpRequest" }
        });
        state.dashboardXhr = xhr;

        xhr.done(function (data) {
            if (!data || !data.is_ok) {
                showError(data && data.error ? data.error : "Could not load the taxon dashboard.");
                $("#id_taxon_dashboard_selected").hide().empty();
                return;
            }
            state.dashboard = data;
            renderTaxon(data.taxon);
            renderSummary(data.summary);
            renderTimeline(data.timeline);
            renderProjects(data.projects);
            renderSamples(data.samples);
        }).fail(function (jqXHR, status) {
            if (status === "abort") {
                return;
            }
            showError("Could not load the taxon dashboard.");
            $("#id_taxon_dashboard_selected").hide().empty();
        }).always(function () {
            if (state.dashboardXhr === xhr) {
                state.dashboardXhr = null;
                $("#id_taxon_dashboard_dashboard_spinner").hide();
            }
        });
    }

    function runSearch(query) {
        if (state.searchXhr) {
            state.searchXhr.abort();
            state.searchXhr = null;
        }
        $("#id_taxon_dashboard_search_spinner").show();

        const xhr = $.ajax({
            url: root().attr("search-url"),
            method: "GET",
            data: tagFilterData({ q: query, mode: state.searchMode }),
            dataType: "json",
            headers: { "X-Requested-With": "XMLHttpRequest" }
        });
        state.searchXhr = xhr;

        xhr.done(function (data) {
            if (!data || !data.is_ok) {
                showError(data && data.error ? data.error : "Could not search report descriptions.");
                return;
            }
            renderCandidates(data.matches || []);
        }).fail(function (jqXHR, status) {
            if (status === "abort") {
                return;
            }
            showError("Could not search report descriptions.");
        }).always(function () {
            if (state.searchXhr === xhr) {
                state.searchXhr = null;
                $("#id_taxon_dashboard_search_spinner").hide();
            }
        });
    }

    $(document).on("change", "#id_taxon_dashboard_tag_filter", function () {
        const raw = $(this).val();
        const parsed = raw ? parseInt(raw, 10) : null;
        state.projectTagId = parsed !== null && !Number.isNaN(parsed) ? parsed : null;

        if (state.searchTimer) {
            clearTimeout(state.searchTimer);
            state.searchTimer = null;
        }
        if (state.searchXhr) {
            state.searchXhr.abort();
            state.searchXhr = null;
            $("#id_taxon_dashboard_search_spinner").hide();
        }
        if (state.dashboardXhr) {
            state.dashboardXhr.abort();
            state.dashboardXhr = null;
            $("#id_taxon_dashboard_dashboard_spinner").hide();
        }
        clearError();

        if (state.selectedTaxid) {
            loadDashboard(state.selectedTaxid);
            return;
        }

        clearDashboardResults();
        $("#id_taxon_dashboard_candidates").empty();
        const query = $("#id_taxon_dashboard_search").val() || "";
        if (query.trim()) {
            runSearch(query);
        }
    });

    $(document).on("change", "#id_taxon_dashboard_search_mode", function () {
        const value = $(this).val() || "report_description";
        state.searchMode = SEARCH_MODES[value] ? value : "report_description";
        updateSearchModeUi();

        if (state.searchTimer) {
            clearTimeout(state.searchTimer);
            state.searchTimer = null;
        }
        if (state.searchXhr) {
            state.searchXhr.abort();
            state.searchXhr = null;
            $("#id_taxon_dashboard_search_spinner").hide();
        }
        if (state.dashboardXhr) {
            state.dashboardXhr.abort();
            state.dashboardXhr = null;
            $("#id_taxon_dashboard_dashboard_spinner").hide();
        }
        clearError();
        clearDashboardResults();
        $("#id_taxon_dashboard_candidates").empty();
        state.selectedTaxid = null;

        const query = $("#id_taxon_dashboard_search").val() || "";
        if (query.trim()) {
            runSearch(query);
        }
    });

    $(document).on("input", "#id_taxon_dashboard_search", function () {
        const query = $(this).val() || "";
        if (state.searchTimer) {
            clearTimeout(state.searchTimer);
            state.searchTimer = null;
        }
        if (state.searchXhr) {
            state.searchXhr.abort();
            state.searchXhr = null;
            $("#id_taxon_dashboard_search_spinner").hide();
        }
        if (state.dashboardXhr) {
            state.dashboardXhr.abort();
            state.dashboardXhr = null;
            $("#id_taxon_dashboard_dashboard_spinner").hide();
        }
        clearError();
        clearDashboardResults();
        $("#id_taxon_dashboard_candidates").empty();
        state.selectedTaxid = null;

        if (!query.trim()) {
            return;
        }
        state.searchTimer = setTimeout(function () {
            state.searchTimer = null;
            runSearch(query);
        }, 300);
    });

    $(document).on("click", ".taxon-dashboard-candidate", function () {
        const taxid = $(this).attr("data-taxid");
        if (!taxid) {
            return;
        }
        $(".taxon-dashboard-candidate").removeClass("active");
        $(this).addClass("active");
        state.selectedTaxid = taxid;
        loadDashboard(taxid);
    });

    $(document).on("click", ".taxon-dashboard-project-row", function (event) {
        if ($(event.target).closest("a").length) {
            return;
        }
        const projectId = parseInt($(this).attr("data-project-id"), 10);
        if (Number.isNaN(projectId)) {
            return;
        }
        state.activeProjectId = state.activeProjectId === projectId ? null : projectId;
        renderProjects(state.dashboard ? state.dashboard.projects : []);
        renderSamples(state.dashboard ? state.dashboard.samples : []);
    });

    $(document).on("click", "#id_taxon_dashboard_project_reset", function () {
        state.activeProjectId = null;
        renderProjects(state.dashboard ? state.dashboard.projects : []);
        renderSamples(state.dashboard ? state.dashboard.samples : []);
    });

    $(document).on("shown.bs.modal", "#id_taxon_dashboard_modal", function () {
        try {
            if (typeof $.unblockUI === "function") {
                $.unblockUI();
            }
        } catch (e) {
            // Ignore unblockUI failures; focus and tag loading must still proceed.
        }
        updateSearchModeUi();
        $("#id_taxon_dashboard_search").trigger("focus");
        loadProjectTags();
    });
})(jQuery);
