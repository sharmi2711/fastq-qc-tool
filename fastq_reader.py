import argparse
import matplotlib.pyplot as plt
import tabulate
import webbrowser
parser = argparse.ArgumentParser(description="FASTQ QC Tool")
parser.add_argument("input_fastq", help="Input FASTQ file")
parser.add_argument("--html", default="fastq_quality_report.html")
args = parser.parse_args()
filename = args.input_fastq
output_html = args.html
count=0
length=[]
gc_values=[]
avg_qualities=[]
all_scores=[]
position_scores=[]
poor_quality_count=0
poor_reads=[]
with open(filename) as f:
    while True:
        header = f.readline().strip()
        if not header:
            break
        if not header.startswith("@"):
            print("Invalid FASTQ header:", header)
            continue
        sequence = f.readline().strip()
        plus = f.readline().strip()
        quality = f.readline().strip()
        if plus != "+":
            print("Invalid FASTQ record:", header)
            continue
        if len(sequence) != len(quality):
            print("Sequence and quality length mismatch:", header)
            continue
        count=count+1
        length.append(len(sequence))
        gc=sequence.count("G")+sequence.count("C")
        if len(sequence)>0:
            gc_percent=(gc/len(sequence))*100
        else:
            gc_percent=0
        gc_values.append(gc_percent)
        scores=[ord(char)-33 for char in quality]
        all_scores.extend(scores)
        for i,score in enumerate(scores):
            if len(position_scores)<=i:
                position_scores.append([])
            position_scores[i].append(score)
        avg_quality=sum(scores)/len(scores)
        if avg_quality>=30:
            status="Excellent"
        elif avg_quality>=20:
            status="Good"
        else:
            status="Poor"
            poor_quality_count += 1
            poor_reads.append({"id": header, "sequence": len(sequence), "quality": quality, "gc_percent": gc_percent})
        avg_qualities.append(avg_quality)
        print("ID:", header)
        print("Sequence:", sequence)
        print("Quality:", quality)
        print(header,"GC%=",gc_percent)
        print(header,"Average Quality=",avg_quality,"-",status)
        print()
if count == 0:
    print("No reads found in FASTQ file.")
    exit()
min_length=min(length)
max_length=max(length)
avg_gc_content=sum(gc_values)/len(gc_values)
gc_deviation=abs(avg_gc_content-50)
gc_score=max(100-(gc_deviation*2),0)
overall_quality=sum(avg_qualities)/len(avg_qualities)
quality_score=min((overall_quality/40)*100, 100)
poor_read_percentage=(poor_quality_count/count)*100
poor_read_score=max(100-poor_read_percentage, 0)
health_score=(quality_score*0.6+poor_read_score*0.2+gc_score*0.2)
if health_score>=85:
    health_status="PASS"
    recommendation="Your FASTQ file is of high quality. No major issues detected."
elif health_score>=70:
    health_status="WARN"
    recommendation="Your FASTQ file is of moderate quality. Consider reviewing the quality scores and GC content."
else: 
    health_status="FAIL"
    recommendation="Your FASTQ file is of poor quality. Consider trimming low-quality reads, filtering out poor-quality sequences, and checking for contamination."
def quality_statistics_table(count,poor_quality_count,min_length,max_length,avg_gc_content,overall_quality,health_score,health_status):
    table_data = [
        ["Total Reads", count],
        ["Poor Quality Reads", poor_quality_count],
        ["Minimum Length", min_length],
        ["Maximum Length", max_length],
        ["Average GC%", avg_gc_content],
        ["Overall Quality", overall_quality],
        ["FASTQ Health Score",f"{health_score:.2f}", "/100"],
        ["QC Status", health_status]
    ]
    print("\n Quality Statistics")
    print(tabulate.tabulate(table_data, headers=["Measure", "Value"], tablefmt="grid"))
quality_statistics_table(count,poor_quality_count,min_length,max_length,avg_gc_content,overall_quality,health_score,health_status)
mean_scores=[]
for pos in position_scores:
    mean_scores.append(sum(pos)/len(pos))
if overall_quality>=30:
    qt="Excellent"
elif overall_quality>=20:
    qt="Good"
else:    
    qt="Poor"
print()
print("\n Quality score analysis")
print("Overall Quality Assessment:", qt)
print("Mean Quality per Position:",mean_scores)
print("Recommendation:", recommendation)
print()
#per base quality plot
plt.figure(figsize=(8,5))
plt.plot(range(1, len(mean_scores)+1),
         mean_scores,
         marker='o')
plt.xlabel("Base Position")
plt.ylabel("Average Quality Score")
plt.title("Per Base Quality")
plt.grid(True)
plt.savefig("per_base_quality.png")
#quality score distribution
plt.figure(figsize=(8,5))
plt.hist(all_scores,
         bins=20,
         edgecolor='black')
plt.xlabel("Phred Score")
plt.ylabel("Frequency")
plt.title("Quality Score Distribution")
plt.savefig("quality_score_distribution.png")
#read_length distribution
plt.figure(figsize=(8,5))
plt.hist(length,bins=20,edgecolor='black')
plt.xlabel("Read Length")
plt.ylabel("Frequency")
plt.title("Read Length Distribution")
plt.savefig("read_length_distribution.png")
#------------------
#generate poor reads html rows
#-------------------
if poor_reads:
    poor_reads_rows = ""
    for read in poor_reads:
        poor_reads_rows += f"""
        <tr>
            <td>{read['id']}</td>
            <td>{read['sequence']}</td>
            <td>{read['quality']}</td>
            <td>{read['gc_percent']}</td>
        </tr>
        """
else:
    poor_reads_rows = """
    <tr>
        <td colspan='4'>
        No poor quality reads detected
        </td>
    </tr>
    """
#-------------------------
#HTML report generation
#-------------------------
html_report = f"""
<!DOCTYPE html>
<html>
<head>
    <title>FASTQ Quality Report</title>
    <style>
        body {{font-family: Arial, sans-serif;margin: 40px;background-color: #f4f4f4;}}
        h1 {{ color: #2c3e50;
             text-align: center;}}
        .card {{
            background: white;
            padding: 20px;
            margin-bottom: 20px;
            border-radius: 10px;
            box-shadow: 0px 0px 5px gray;}}
        table {{
            border-collapse: collapse;
            width: 60%;
        }}
        th, td {{
            border: 1px solid black;
            padding: 8px;
            text-align: left;
        }}
        th {{
            background-color: #3498db;
            color: white;
        }}
    </style>
</head>
<body>
<h1>FASTQ Quality Analysis Report</h1>
<div class="card">
<h2>Summary Statistics</h2>
<table>
<tr>
<th>Metric</th>
<th>Value</th>
</tr>
<tr><td>Total Reads</td><td>{count}</td></tr>
<tr><td>Poor Quality Reads</td><td>{poor_quality_count}</td></tr>
<tr><td>Minimum Length</td><td>{min_length}</td></tr>
<tr><td>Maximum Length</td><td>{max_length}</td></tr>
<tr><td>Average GC%</td><td>{avg_gc_content:.2f}</td></tr>
<tr><td>Overall Quality</td><td>{overall_quality:.2f}</td></tr>
<tr><td>FASTQ Health Score</td><td>{health_score:.2f} / 100</td></tr>
<tr><td>QC Status</td><td>{health_status}</td></tr>
</table>
<h2>Recommendation</h2><p>{recommendation}</p>
<h2>Poor Quality Reads</h2>
<table>
<tr>
<th>Read ID</th>
<th>Length</th>
<th>Quality</th>
<th>GC %</th>
</tr>
{poor_reads_rows}
</table>
</div>
<div class="card">
<h2>Per Base Quality Plot</h2>
<img src="per_base_quality.png" alt="Per Base Quality Plot" style="width:100%;height:auto;">
</div>
<div class="card">
<h2>Quality Score Distribution</h2>
<img src="quality_score_distribution.png" alt="Quality Score Distribution" style="width:100%;height:auto;">
</div>
<div class="card">
<h2>Read Length Distribution</h2>
<img src="read_length_distribution.png" alt="Read Length Distribution" style="width:100%;height:auto;">
</div>
</body>
</html>
"""
with open(output_html, "w") as report_file:
    report_file.write(html_report)
print(f"HTML report generated: {output_html}")
webbrowser.open(output_html)


        

