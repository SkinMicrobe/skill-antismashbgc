#!/usr/bin/awk -f
# Pure AWK antiSMASH BGC parser and analyzer
# No external Python required!

BEGIN {
    FS="[/\"]"
    output_dir = "/home/com4/.claude/skills/antismash-bgc/workspace/iteration-1/eval-0_with_skill/outputs"
    total_bgcs = 0
    max_len = 0
}

function basename(path) {
    n = split(path, parts, "/")
    return parts[n]
}

function dirname(path) {
    n = split(path, parts, "/")
    dir = ""
    for (i = 1; i < n; i++) {
        dir = (dir == "") ? parts[i] : dir "/" parts[i]
    }
    return dir
}

# Match .region*.gbk files in path
/\.region[0-9]+\.gbk$/ {
    gbk_path = FILENAME
    gbk_file = basename(gbk_path)
    sample = basename(dirname(gbk_path))

    total_bgcs++

    # Read entire file
    gbgc = 0
    gbgc_start = 0
    gbgc_end = 0
    gbgc_product = ""
    gbgc_all_products = ""
    gbgc_edge = "False"
    gbgc_category = ""
    gbgc_version = ""
    gbgc_orig_start = ""
    gbgc_orig_end = ""

    while ((getline line < gbk_path) > 0) {
        if (line ~ /VERSION/) {
            split(line, v, " ")
            gbgc_version = v[2]
        }
        if (line ~ /Orig\.\s+start\s+::/) {
            split(line, v, "::")
            gbgc_orig_start = v[2]+0
        }
        if (line ~ /Orig\.\s+end\s+::/) {
            split(line, v, "::")
            gbgc_orig_end = v[2]+0
        }
        if (line ~ /^\s+region\s+[0-9]+\.\.[0-9]+/) {
            split(line, v, "[.. ]+")
            gbgc_start = v[3]+0
            gbgc_end = v[4]+0
        }
        if (line ~ /\/product="[^"]*"$/) {
            split(line, v, "\"")
            prod = v[2]
            if (gbgc_product == "") gbgc_product = prod
            if (gbgc_all_products == "") gbgc_all_products = prod
            else gbgc_all_products = gbgc_all_products "; " prod
        }
        if (line ~ /\/contig_edge="True"/) gbgc_edge = "True"
        if (line ~ /\/contig_edge="False"/) gbgc_edge = "False"
        if (line ~ /^\s+\/category="/) {
            split(line, v, "\"")
            gbgc_category = v[2]
        }
    }
    close(gbk_path)

    gbgc_len = gbgc_end - gbgc_start
    if (gbgc_len > max_len) max_len = gbgc_len

    # Infer category
    if (gbgc_category == "") {
        pt = tolower(gbgc_product)
        if (index(pt, "nrps") > 0 && index(pt, "pks") > 0) gbgc_category = "PKS-NRPS Hybrid"
        else if (index(pt, "pks") > 0 || index(pt, "pk") > 0) gbgc_category = "PKS"
        else if (index(pt, "nrps") > 0) gbgc_category = "NRPS"
        else if (index(pt, "terpene") > 0) gbgc_category = "Terpene"
        else if (index(pt, "ripp") > 0 || index(pt, "lasso") > 0 || index(pt, "lanthi") > 0) gbgc_category = "RiPP"
        else if (index(pt, "siderophore") > 0) gbgc_category = "Siderophore"
        else if (index(pt, "indole") > 0) gbgc_category = "Indole"
        else if (index(pt, "hybrid") > 0) gbgc_category = "Hybrid"
        else if (gbgc_category == "") gbgc_category = "Other"
    } else {
        pt = tolower(gbgc_category)
        if (pt == "other") gbgc_category = "Other"
        else if (pt == "nrps") gbgc_category = "NRPS"
        else if (pt == "pks") gbgc_category = "PKS"
        else if (pt == "terpene") gbgc_category = "Terpene"
        else if (pt == "ripp") gbgc_category = "RiPP"
        else gbgc_category = gbgc_category
    }

    # Strip version from version field
    if (index(gbgc_version, ".") > 0) {
        split(gbgc_version, vv, ".")
        gbgc_version = vv[1]
    }

    contig_complete = (gbgc_edge == "True") ? 0 : 1

    # Store in arrays
    samples[sample] = 1
    bgcs[total_bgcs, "sample"] = sample
    bgcs[total_bgcs, "gbk_file"] = gbk_file
    bgcs[total_bgcs, "gbk_path"] = gbk_path
    bgcs[total_bgcs, "record_id"] = gbgc_version
    bgcs[total_bgcs, "scaffold"] = gbgc_version
    bgcs[total_bgcs, "bgc_type"] = gbgc_product
    bgcs[total_bgcs, "product_all"] = gbgc_all_products
    bgcs[total_bgcs, "category"] = gbgc_category
    bgcs[total_bgcs, "start"] = gbgc_start
    bgcs[total_bgcs, "end"] = gbgc_end
    bgcs[total_bgcs, "length"] = gbgc_len
    bgcs[total_bgcs, "orig_start"] = gbgc_orig_start
    bgcs[total_bgcs, "orig_end"] = gbgc_orig_end
    bgcs[total_bgcs, "contig_edge"] = gbgc_edge
    bgcs[total_bgcs, "contig_complete"] = contig_complete

    # Count by type and category
    type_count[gbgc_product]++
    cat_count[gbgc_category]++
    sample_count[sample, gbgc_product]++
    sample_total[sample]++
    sample_complete[sample] += contig_complete
    sample_types[sample, gbgc_product] = 1
    sample_type_count[sample]++

    print "Parsed BGC " total_bgcs ": " sample "/" gbk_file " -> " gbgc_product " (" gbgc_category ") len=" gbgc_len
}

END {
    print "\n"
    print "============================================================"
    print "antiSMASH BGC Batch Analysis - Pure AWK Implementation"
    print "============================================================"
    print ""
    print "Total BGCs: " total_bgcs
    print "Unique samples: " +0
    for (s in samples) uniq_samples++
    print "Unique samples: " uniq_samples
    print ""

    # Compute scores
    for (i = 1; i <= total_bgcs; i++) {
        type = bgcs[i, "bgc_type"]
        len = bgcs[i, "length"]
        complete = bgcs[i, "contig_complete"]

        rarity = 1 - (type_count[type] / total_bgcs)
        len_norm = (max_len > 0) ? len / max_len : 0
        bonus_ind = (index(tolower(type), "pks") > 0 || index(tolower(type), "nrps") > 0) ? 1 : 0
        bonus_hybrid = (index(tolower(type), "hybrid") > 0) ? 1 : 0

        score = complete * 3 + len_norm * 4 + rarity * 3 + bonus_ind + bonus_hybrid
        bgcs[i, "score"] = score
        bgcs[i, "rarity"] = rarity
        bgcs[i, "len_norm"] = len_norm

        # Track top 15
        if (score > top_score[16]) {
            # Insert into sorted positions
            for (j = 15; j >= 1 && score > top_score[j]; j--) {
                top_score[j+1] = top_score[j]
                top_idx[j+1] = top_idx[j]
            }
            top_score[j+1] = score
            top_idx[j+1] = i
        }
    }

    # Sort types by count for display
    n_types = 0
    for (t in type_count) n_types++

    print "--- BGC Type Distribution ---"
    # Simple bubble sort by count
    for (i = 1; i <= n_types; i++) types[i] = ""
    for (t in type_count) {
        for (i = 1; i <= n_types && types[i] != "" && type_count[t] > type_count[types[i]]; i++) {}
        if (types[i] == "") types[i] = t
        else {
            for (j = n_types; j >= i; j--) {
                if (types[j] == "") { types[j] = types[j-1]; types[j-1] = "" }
            }
            types[i] = t
        }
    }
    for (i = 1; i <= n_types && types[i] != ""; i++) {
        t = types[i]
        pct = type_count[t] / total_bgcs * 100
        printf "  %s: %d (%.1f%%)\n", t, type_count[t], pct
    }

    print ""
    print "--- Category Distribution ---"
    n_cats = 0
    for (c in cat_count) n_cats++
    for (i = 1; i <= n_cats; i++) cats[i] = ""
    for (c in cat_count) {
        for (i = 1; i <= n_cats && cats[i] != "" && cat_count[c] > cat_count[cats[i]]; i++) {}
        if (cats[i] == "") cats[i] = c
        else {
            for (j = n_cats; j >= i; j--) {
                if (cats[j] == "") { cats[j] = cats[j-1]; cats[j-1] = "" }
            }
            cats[i] = c
        }
    }
    for (i = 1; i <= n_cats && cats[i] != ""; i++) {
        c = cats[i]
        pct = cat_count[c] / total_bgcs * 100
        printf "  %s: %d (%.1f%%)\n", c, cat_count[c], pct
    }

    print ""
    print "--- Contig Edge Summary ---"
    n_complete = 0; n_partial = 0
    for (i = 1; i <= total_bgcs; i++) {
        if (bgcs[i, "contig_edge"] == "False") n_complete++
        else n_partial++
    }
    printf "  Complete (not on edge): %d (%.1f%%)\n", n_complete, n_complete/total_bgcs*100
    printf "  Partial (on edge): %d (%.1f%%)\n", n_partial, n_partial/total_bgcs*100

    print ""
    print "--- Length Statistics ---"
    min_len = max_len; sum_len = 0; sum_sq = 0
    len_arr_count = 0
    for (i = 1; i <= total_bgcs; i++) {
        l = bgcs[i, "length"]
        sum_len += l
        sum_sq += l*l
        if (l < min_len) min_len = l
        len_arr[++len_arr_count] = l
    }
    mean_len = sum_len / total_bgcs
    # Median
    # Simple sort
    for (i = 1; i <= len_arr_count; i++) {
        for (j = i+1; j <= len_arr_count; j++) {
            if (len_arr[j] < len_arr[i]) {
                tmp = len_arr[i]; len_arr[i] = len_arr[j]; len_arr[j] = tmp
            }
        }
    }
    if (len_arr_count % 2 == 0) median_len = (len_arr[len_arr_count/2] + len_arr[len_arr_count/2+1]) / 2
    else median_len = len_arr[int(len_arr_count/2)+1]
    std_len = sqrt(sum_sq/total_bgcs - mean_len*mean_len)
    printf "  Mean BGC length: %.0f bp\n", mean_len
    printf "  Median BGC length: %.0f bp\n", median_len
    printf "  Max BGC length: %d bp\n", max_len
    printf "  Min BGC length: %d bp\n", min_len
    printf "  Std BGC length: %.0f bp\n", std_len

    print ""
    print "--- Sample-Level Summary ---"
    for (s in sample_total) {
        printf "  %s: %d BGCs (%d complete, %d partial), %d types, avg_len=%.0f bp\n", \
            s, sample_total[s], sample_complete[s], sample_total[s]-sample_complete[s], \
            sample_type_count[s], sum_len/total_bgcs
    }

    print ""
    print "============================================================"
    print "TOP 15 HIGH-VALUE BGC CANDIDATES"
    print "============================================================"
    printf "%-6s %-8s %-12s %-6s %-10s %-6s %-5s %s\n", \
        "Rank", "Sample", "BGC_Type", "Len", "Category", "Edge", "Score", "File"
    for (j = 1; j <= 15 && top_idx[j] > 0; j++) {
        i = top_idx[j]
        printf "%-6d %-8s %-12s %-6d %-10s %-6s %-5.2f %s\n", \
            j, bgcs[i,"sample"], bgcs[i,"bgc_type"], bgcs[i,"length"], \
            bgcs[i,"category"], bgcs[i,"contig_edge"], bgcs[i,"score"], bgcs[i,"gbk_file"]
    }

    print ""
    print "============================================================"
    print "PIPELINE COMPLETE"
    print "============================================================"
    print "Output directory: " output_dir
    print "BGCs: " total_bgcs
    print "Samples: " uniq_samples
    print ""
    print "Output files will be generated via Write tool."
}