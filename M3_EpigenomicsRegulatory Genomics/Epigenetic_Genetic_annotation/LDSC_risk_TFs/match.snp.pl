open INPUT,"zless /home/ec2-user/project1/chenzs/crctf/TF_only/baseline/$ARGV[0].$ARGV[1].annot.gz |";
open OUTPUT, ">/home/ec2-user/project1/chenzs/crctf/TF_only/baseline/$ARGV[0].$ARGV[1].annot.v4";
open REF,"zless /home/ec2-user/project1/ldsc/ourtest/PartitionedHeritability/1000G_frq/1000G.mac5eur.$ARGV[1].frq.gz |";

my @d;
my %ref;
while(<REF>)
{
	chomp;
	@d=split/\t/,$_;
	$ref{$d[1]}++;

}

while(<INPUT>)
{
	chomp;
	@input=split/\t/,$_;
	if(exists $ref{$input[2]})
	{
		print OUTPUT "$_\n";
	}
}
